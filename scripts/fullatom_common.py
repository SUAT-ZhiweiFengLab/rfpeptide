#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fullatom_common.py — Phase 3 全原子流程的公共纯 numpy 层（零重依赖）

设计原则
  * 只用 numpy + 标准库。不 import pyrosetta / openmm / pdbfixer。
    这样 OpenMM 后端（脚本 14）与 PyRosetta 后端（脚本 11）共享同一份
    输入解析、序列比对、受体移植、几何判据实现，避免两套后端出现口径漂移。
  * 所有几何判据的符号约定在此单点定义（见 dihedral / ss_geometry），
    下游报告不再各自实现，杜绝"两份报告看似互相矛盾"。

被谁使用
  * scripts/11_sidechain_reconstruction.py  （PyRosetta 后端，--dry-run 即纯本层）
  * scripts/14_sidechain_reconstruction_openmm.py（OpenMM 后端）
  * scripts/12_verify_fullatom_outputs.py   （可选，复用 dihedral / 常量）

回归闸门
  重构后 `python scripts/11_sidechain_reconstruction.py --mode cyclic --dry-run
  --samples all` 必须仍为 160/160（cyclic）与 160/160（linear）。
"""
from __future__ import annotations

import csv
import glob
import math
import os
import sys

import numpy as np

# --------------------------------------------------------------------- 残基与原子常量
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
AA1_TO_3 = {v: k for k, v in AA3_TO_1.items()}

# 主链原子名（移植受体侧链时要排除；OXT 也算主链）
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}

# --------------------------------------------------------------------- 二硫键几何参考值
SS_SG_SG_IDEAL = 2.03     # A，理想 Sg-Sg 共价距离
SS_SG_SG_MAX = 2.5        # A，超过则认为未成键
SS_DIHEDRAL_IDEAL = 90.0  # deg，CB-SG-SG-CB 手性绝对值理想值
SS_DIHEDRAL_ABS_MIN = 60.0   # deg，plausible 下界
SS_DIHEDRAL_ABS_MAX = 120.0  # deg，plausible 上界

# --------------------------------------------------------------------- BLOSUM62
# 行/列顺序固定为 _B62_ORDER，勿改（改了会让 B62_IDX 与矩阵错位）
_B62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B62 = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
B62 = np.array([[int(x) for x in row.split()] for row in _B62.strip().splitlines()],
               dtype=np.int32)
B62_IDX = {a: i for i, a in enumerate(_B62_ORDER)}

# 默认参数（与脚本 11 的历史行为保持一致，勿随意改动）
DEFAULT_GAP_OPEN = -11
DEFAULT_GAP_EXTEND = -1


# --------------------------------------------------------------------- PDB 解析
def parse_pdb_chains(path):
    """返回 {chain: [ {resseq, icode, resname, atoms:{name:[x,y,z]}} , ... ]}

    只取 ATOM（排除 HETATM 配体，例如 7zkr 里的 LE1 甲硫氨酸类似物；
    OpenMM/PDBFixer 侧必须用 removeHeterogens 复现同一语义），
    altloc 只接受空或 A。

    保留残基出现顺序：poly-Gly 骨架的 resseq 可能存在跳号/乱序，
    按出现顺序索引才不会错位（参见脚本 09 的 chain_ca 修复）。
    """
    chains = {}
    order = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            name = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21]
            try:
                resseq = int(line[22:26])
                xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            except ValueError:
                continue
            icode = line[26]
            key = (resseq, icode)
            ch = chains.setdefault(chain, [])
            if not order.setdefault(chain, {}):
                order[chain] = {}
            if key not in order[chain]:
                order[chain][key] = len(ch)
                ch.append({"resseq": resseq, "icode": icode,
                           "resname": resname, "atoms": {}})
            ch[order[chain][key]]["atoms"][name] = xyz
    return chains


def chain_seq(residues):
    """残基列表 -> 单字母序列（未知残基记作 X）。"""
    return "".join(AA3_TO_1.get(r["resname"], "X") for r in residues)


def chain_ca(residues):
    """按残基顺序取 CA，返回 (coords, kept_idx)。缺失 CA 的残基被跳过。"""
    coords, kept = [], []
    for i, r in enumerate(residues):
        ca = r["atoms"].get("CA")
        if ca is not None:
            coords.append(ca)
            kept.append(i)
    return (np.asarray(coords, dtype=np.float64) if coords else np.zeros((0, 3))), kept


# --------------------------------------------------------------------- 几何
def dihedral(p0, p1, p2, p3):
    """四点二面角（度）。

    【符号约定单点定义】与脚本 12 的实现完全一致（输入依次为 p0..p3，
    即 A-B-C-D 的 B=C 中心键两侧）。全流程只允许调用本函数计算
    CB-SG-SG-CB，禁止各脚本自行实现，否则会出现"同一条结构两个符号"。
    退化时返回 nan。
    """
    p0 = np.asarray(p0, dtype=np.float64)
    p1 = np.asarray(p1, dtype=np.float64)
    p2 = np.asarray(p2, dtype=np.float64)
    p3 = np.asarray(p3, dtype=np.float64)
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = np.cross(b0, b1)
    n2 = np.cross(b1, b2)
    nn1 = np.linalg.norm(n1)
    nn2 = np.linalg.norm(n2)
    if nn1 < 1e-8 or nn2 < 1e-8 or np.linalg.norm(b1) < 1e-8:
        return float("nan")
    m = np.cross(n1 / nn1, b1 / np.linalg.norm(b1))
    x = np.dot(n1 / nn1, n2 / nn2)
    y = np.dot(m, n2 / nn2)
    return float(math.degrees(math.atan2(y, x)))


def dist(a, b):
    """两点欧氏距离（A）。"""
    return float(np.linalg.norm(np.asarray(a, dtype=np.float64)
                                - np.asarray(b, dtype=np.float64)))


def angle_deg(a, b, c):
    """三点夹角（度），顶点为 b。"""
    A = np.asarray(a, np.float64) - np.asarray(b, np.float64)
    C = np.asarray(c, np.float64) - np.asarray(b, np.float64)
    na, nc = np.linalg.norm(A), np.linalg.norm(C)
    if na < 1e-8 or nc < 1e-8:
        return float("nan")
    cosv = float(np.clip(np.dot(A, C) / (na * nc), -1.0, 1.0))
    return float(math.degrees(math.acos(cosv)))


def ss_geometry(res_first, res_last):
    """从两个 CYS 残基的 atoms 字典算出二硫键几何。

    返回 dict:
      sg_sg  : Sg-Sg 距离 (A) 或 None
      dih    : CB-SG-SG-CB 二面角 (deg) 或 None
      dih_abs: 二面角绝对值（判据只看幅值，规避符号约定差异）
      bonded : sg_sg <= SS_SG_SG_MAX
      plausible: bonded 且 60 <= |dih| <= 120
      reason : 不可计算的说明（原子缺失等）
    """
    a1 = res_first.get("atoms", {})
    a2 = res_last.get("atoms", {})
    out = {"sg_sg": None, "dih": None, "dih_abs": None,
           "bonded": False, "plausible": False, "reason": ""}
    missing = [n for n in ("SG", "CB") if n not in a1] + \
              [f"last:{n}" for n in ("SG", "CB") if n not in a2]
    if missing:
        out["reason"] = "missing atoms: " + ",".join(missing)
        return out
    out["sg_sg"] = round(dist(a1["SG"], a2["SG"]), 3)
    d = dihedral(a1["CB"], a1["SG"], a2["SG"], a2["CB"])
    if d == d:  # not nan
        out["dih"] = round(d, 2)
        out["dih_abs"] = round(abs(d), 2)
    out["bonded"] = out["sg_sg"] <= SS_SG_SG_MAX
    out["plausible"] = bool(
        out["bonded"] and out["dih_abs"] is not None
        and SS_DIHEDRAL_ABS_MIN <= out["dih_abs"] <= SS_DIHEDRAL_ABS_MAX)
    return out


# --------------------------------------------------------------------- 序列比对（BLOSUM62 + affine gap）
def nw_align(seq_a, seq_b, gap_open=DEFAULT_GAP_OPEN, gap_extend=DEFAULT_GAP_EXTEND):
    """BLOSUM62 全局比对（affine gap）。

    返回 [(i, j), ...]，仅含 a、b 两侧均非 gap 的匹配位点，
    按序列顺序排列。i 索引 seq_a，j 索引 seq_b。
    """
    n, m = len(seq_a), len(seq_b)
    NEG = -10 ** 9
    M = np.full((n + 1, m + 1), NEG, dtype=np.float64)
    X = np.full((n + 1, m + 1), NEG, dtype=np.float64)  # gap in b（消耗 a）
    Y = np.full((n + 1, m + 1), NEG, dtype=np.float64)  # gap in a（消耗 b）
    M[0, 0] = 0.0
    for i in range(1, n + 1):
        X[i, 0] = gap_open + gap_extend * (i - 1)
    for j in range(1, m + 1):
        Y[0, j] = gap_open + gap_extend * (j - 1)
    for i in range(1, n + 1):
        ai = B62_IDX.get(seq_a[i - 1])
        for j in range(1, m + 1):
            bj = B62_IDX.get(seq_b[j - 1])
            s = B62[ai, bj] if (ai is not None and bj is not None) else -4
            M[i, j] = max(M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]) + s
            X[i, j] = max(M[i - 1, j] + gap_open, X[i - 1, j] + gap_extend)
            Y[i, j] = max(M[i, j - 1] + gap_open, Y[i, j - 1] + gap_extend)
    i, j = n, m
    state = int(np.argmax([M[n, m], X[n, m], Y[n, m]]))
    pairs = []
    while i > 0 or j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            prev = int(np.argmax([M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]]))
            i, j, state = i - 1, j - 1, prev
        elif state == 1:
            prev_state = 0 if M[i - 1, j] + gap_open >= X[i - 1, j] + gap_extend else 1
            i, state = i - 1, prev_state
        else:
            prev_state = 0 if M[i, j - 1] + gap_open >= Y[i, j - 1] + gap_extend else 2
            j, state = j - 1, prev_state
    pairs.reverse()
    return [(a, b) for a, b in pairs if a >= 0 and b >= 0]


def kabsch(P, Q):
    """求 R、t 使 R@P + t 最接近 Q（P、Q 均为 (N,3)）。含镜像修正。"""
    P = np.asarray(P, dtype=np.float64)
    Q = np.asarray(Q, dtype=np.float64)
    Pc = P.mean(axis=0)
    Qc = Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = Qc - R @ Pc
    return R, t


def apply_rt(xyz, R, t):
    return (R @ np.asarray(xyz, dtype=np.float64)) + t


def rmsd(A, B):
    A = np.asarray(A, dtype=np.float64)
    B = np.asarray(B, dtype=np.float64)
    return float(np.sqrt(np.mean(np.sum((A - B) ** 2, axis=1))))


# --------------------------------------------------------------------- FASTA 解析
def read_designs(fa_path):
    """只返回设计记录（header 含 'T='）。

    ProteinMPNN 输出的 .fa 有 9 条记录，第 1 条是 native（全 Gly 骨架序列，
    header 不带 T=），第 2~9 条才是设计。取第一条会拿到全 G 序列 —— 这是
    用户原始示例脚本的缺陷 1。
    """
    recs, hdr, buf = [], None, []
    with open(fa_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf)))
                hdr, buf = line, []
            else:
                buf.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(buf)))
    return [(h, s) for h, s in recs if "T=" in h]


# --------------------------------------------------------------------- 任务枚举（输入解析层）
def resolve_subset(subset, root, mode):
    """把 --subset 解析成 stem 列表。

    disulfide8：读 Phase 2 的 outputs/verification_template_{mode}.csv，
    取 disulfide_plausible == "True" 的行，并把 tag 去掉 "{mode}_" 前缀。
    """
    if not subset:
        return None
    if subset == "disulfide8":
        csv_path = os.path.join(root, "outputs", f"verification_template_{mode}.csv")
        if not os.path.exists(csv_path):
            raise SystemExit(f"找不到 {csv_path}，无法解析 subset=disulfide8")
        stems = []
        with open(csv_path) as fh:
            for row in csv.DictReader(fh):
                if row.get("disulfide_plausible") == "True":
                    stems.append(row["tag"][len(mode) + 1:])
        return sorted(set(stems))
    return [s.strip() for s in subset.split(",") if s.strip()]


def parse_samples(samples, n_designs=8):
    """把 --samples 解析成 1-based 采样序号列表。

    接受 "all"、单个整数（str 或 int）、逗号分隔串。
    越界序号在 build_jobs 里逐条跳过，此处只做解析。
    """
    if isinstance(samples, int):
        return [samples]
    s = str(samples).strip()
    if s == "all":
        return list(range(1, n_designs + 1))
    return [int(x) for x in s.split(",") if x.strip()]


def build_jobs(root, mode, subset=None, samples="1", stem_glob="diffused_ggc_*.pdb"):
    """生成任务列表：每个 (stem, sample) 一项。

    每项包含 stem / tag / sample / pdb / fasta / header / seq。
    路径契约：tag = f"{mode}_{stem}"，
              fasta = outputs/mpnn_fixed/{tag}/seqs/{tag}.fa
    缺失 FASTA 或无设计记录时打印 [skip] 并跳过（不静默失败：
    脚本 13 会统计 job 数并与期望值比对）。
    """
    pdb_dir = os.path.join(root, "outputs", f"templated_{mode}")
    stems_in_dir = sorted(
        os.path.splitext(os.path.basename(p))[0]
        for p in glob.glob(os.path.join(pdb_dir, stem_glob))
    )
    if not stems_in_dir:
        raise SystemExit(f"{pdb_dir} 下没有 {stem_glob}")

    picked = resolve_subset(subset, root, mode)
    if picked:
        missing = [s for s in picked if s not in stems_in_dir]
        if missing:
            raise SystemExit(f"subset 中的 stem 不存在: {missing}")
        stems = picked
    else:
        stems = stems_in_dir

    wanted = parse_samples(samples)

    jobs = []
    for stem in stems:
        tag = f"{mode}_{stem}"
        fa = os.path.join(root, "outputs", "mpnn_fixed", tag, "seqs", f"{tag}.fa")
        if not os.path.exists(fa):
            print(f"[skip] FASTA 缺失: {fa}", file=sys.stderr)
            continue
        designs = read_designs(fa)
        if not designs:
            print(f"[skip] {fa} 无 T= 设计记录", file=sys.stderr)
            continue
        for s in wanted:
            if s > len(designs) or s < 1:
                continue
            jobs.append({
                "stem": stem, "tag": tag, "sample": s,
                "pdb": os.path.join(pdb_dir, f"{stem}.pdb"),
                "fasta": fa,
                "header": designs[s - 1][0],
                "seq": designs[s - 1][1],
            })
    return jobs


# --------------------------------------------------------------------- 受体移植（纯几何）
def graft_receptor(pdb_chains, crystal_chains, pep_chain, rec_chain,
                   crystal_chain="A", max_rmsd=1.0):
    """把晶体侧链搬到输出骨架上（受体链在 RFdiffusion 输出里也只有 N/CA/C/O）。

    返回 dict:
      R, t          : Kabsch 变换（晶体 -> 输出坐标系）
      pairs         : 序列比对得到的 (crystal_i, output_j) 对
      receptor_rmsd : 叠加后 CA RMSD (A)
      identity_pct  : 比对区间序列一致性 (%)
      graft_mode    : "transplant" 或 "transplant+full_repack"
      degraded      : receptor_rmsd > max_rmsd
      cells         : [(output_rec_idx, crystal_residue, sidechain_atoms_transformed)]
      n_sidechain_cells : 有侧链可移植的残基数
    """
    out_rec = pdb_chains[rec_chain]
    cry_rec = crystal_chains[crystal_chain]
    seq_out = chain_seq(out_rec)
    seq_cry = chain_seq(cry_rec)

    pairs = nw_align(seq_cry, seq_out)
    if len(pairs) < 3:
        raise RuntimeError(f"受体比对失败: 仅 {len(pairs)} 对")

    ident = sum(1 for i, j in pairs if seq_cry[i] == seq_out[j])
    identity_pct = round(100.0 * ident / len(pairs), 2)

    P = np.asarray([cry_rec[i]["atoms"]["CA"] for i, _ in pairs], dtype=np.float64)
    Q = np.asarray([out_rec[j]["atoms"]["CA"] for _, j in pairs], dtype=np.float64)
    R, t = kabsch(P, Q)
    rec_rmsd = rmsd(P @ R.T + t, Q)

    cells = []
    for i, j in pairs:
        cry_res = cry_rec[i]
        side = {}
        for aname, xyz in cry_res["atoms"].items():
            if aname in BACKBONE_ATOMS:
                continue
            if aname.startswith("H") or aname[0].isdigit():
                continue
            side[aname] = apply_rt(xyz, R, t)
        if side:
            cells.append((j, cry_res, side))

    return {
        "R": R, "t": t, "pairs": pairs,
        "receptor_rmsd": round(rec_rmsd, 3),
        "identity_pct": identity_pct,
        "graft_mode": "transplant" if rec_rmsd <= max_rmsd else "transplant+full_repack",
        "degraded": rec_rmsd > max_rmsd,
        "cells": cells,
        "n_sidechain_cells": len(cells),
    }


def pick_chains(pdb_chains, pep_chain, rec_chain, max_pep_len=30):
    """探测肽链与受体链。默认 A=肽、B=受体；不符时按长度自动纠正。"""
    chains = list(pdb_chains.keys())
    if pep_chain in pdb_chains and rec_chain in pdb_chains:
        return pep_chain, rec_chain
    lengths = {c: len(pdb_chains[c]) for c in chains}
    rec = max(lengths, key=lengths.get)
    pep_cands = [c for c in chains if c != rec and lengths[c] <= max_pep_len]
    pep = min(pep_cands, key=lambda c: lengths[c]) if pep_cands else min(
        [c for c in chains if c != rec], key=lambda c: lengths[c])
    return pep, rec


def validate_peptide(seq, out_pep_res, tag="", sample=0):
    """长度一致性与 GGC 前缀 / C 后缀 / 中间段不得含 C 的硬校验。

    返回 problems 列表；空列表表示通过。tag/sample 仅用于调用方记录。
    """
    problems = []
    if len(seq) != len(out_pep_res):
        problems.append(f"len(fasta)={len(seq)} != len(pdb_pep)={len(out_pep_res)}")
    if not seq.startswith("GGC"):
        problems.append("not GGC prefix")
    if not seq.endswith("C"):
        problems.append("not C suffix")
    if len(seq) > 4 and "C" in seq[3:-1]:
        problems.append("C in middle segment")
    return problems


__all__ = [
    "AA3_TO_1", "AA1_TO_3", "BACKBONE_ATOMS",
    "SS_SG_SG_IDEAL", "SS_SG_SG_MAX", "SS_DIHEDRAL_IDEAL",
    "SS_DIHEDRAL_ABS_MIN", "SS_DIHEDRAL_ABS_MAX",
    "B62", "B62_IDX",
    "parse_pdb_chains", "chain_seq", "chain_ca",
    "dihedral", "dist", "angle_deg", "ss_geometry",
    "nw_align", "kabsch", "apply_rt", "rmsd",
    "read_designs", "resolve_subset", "parse_samples", "build_jobs",
    "graft_receptor", "pick_chains", "validate_peptide",
]
