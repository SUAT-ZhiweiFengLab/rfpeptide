#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""12_verify_fullatom_outputs.py — 全原子产物的独立几何校验

与 11 解耦：**不导入 PyRosetta**，只用 numpy + 纯 python 解析 PDB。
这样即使 PyRosetta 环境损坏，也能复算几何量。

核心职责
  1. 在 Sg 原子级别回答"二硫键是否成立"（Phase 2 只用 Cα 代理，是近似）
  2. 找误配的二硫键（其它 Cys 对是否也靠近）
  3. 界面接触 / 穿插检查
  4. 把 11 的 Rosetta 打分（dG_separated 等）与 Phase 2 的 Cα 代理列合并到同一张表

【两套指标不可互换】
  Phase 2  disulfide_plausible : Cα3–CαL <= 6.5 A，几何代理，粗筛
  Phase 3  disulfide_bonded    : SG3–SGL <= 2.5 A 且 CB-SG-SG-CB 二面角合理
  两者并列输出，禁止相互替代。

用法
  python scripts/12_verify_fullatom_outputs.py --mode cyclic
  python scripts/12_verify_fullatom_outputs.py --mode cyclic --out-prefix outputs/verification_fullatom_cyclic
"""
import argparse
import csv
import json
import math
import os
import sys

import numpy as np

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # Rosetta 二硫键化后的残基名（11 拓扑化成功时会写成 CYD）
    "CYD": "C", "CYX": "C",
}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}

SS_SG_SG_MAX = 2.5          # A，成键判据
SS_DIHEDRAL_ABS_MIN = 60.0  # deg
SS_DIHEDRAL_ABS_MAX = 120.0 # deg
IFACE_CUTOFF = 4.0          # A，重原子接触
CLASH_CUTOFF = 2.0          # A，非键合重原子对，视为穿插

REQUIRED = ["sg_sg_dist", "cb_sg_sg_cb", "disulfide_bonded",
            "n_ion_pairs", "iface_contacts", "min_iface_dist", "seq_match"]


# ----------------------------------------------------------------------------- 解析
# OpenMM 的 PDBFile.writeFile 会把任何不在其内部标准残基表里的残基写成 HETATM。
# 二硫键处理后的 CYX（以及某些工具写出的 CSE/SEP/TPO 等修饰残基）因此落成
# HETATM。而 Rosetta 后端（脚本 11）输出的是 ATOM。若只读 ATOM，openmm 产物里
# 整个 CYX 残基会消失 —— 表现为 seq_match=False、sg_sg_dist 为空、
# 界面接触数暴涨（残基缺失导致编号错位）。所以这里接受"氨基酸类 HETATM"，
# 只排除水、离子与真正的非氨基酸配体。
WATER_RES = {"HOH", "WAT", "DOD", "H2O", "TIP", "TIP3", "SOL"}
ION_RES = {"NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "CU", "SO4", "PO4",
           "NO3", "ACT", "GOL", "EDO", "PEG", "MSE_ION"}


_KNOWN_AA1 = set(AA3_TO_1.values()) | {"X"}


def _is_polymer_resname(resname):
    """该残基名是否视为肽链残基（含修饰氨基酸），需纳入几何计算。"""
    if resname in WATER_RES or resname in ION_RES:
        return False
    if resname in AA3_TO_1:          # 20 种标准 + CYD/CYX（本项目会产出）
        return True
    # 兜底：3 字母且首字母能映射成氨基酸单字母（覆盖 SEP/TPO/CSE 等修饰残基）
    return len(resname) == 3 and resname[:1] in _KNOWN_AA1


def parse_pdb(path):
    """返回 {chain: [ {resseq, icode, resname, atoms:{name: np.array}} ]}

    同时接受 ATOM 与"氨基酸类 HETATM"两条记录类型。氢原子保留（几何判据只用
    重原子，由调用方过滤），altloc 仅取空/A。
    """
    chains, seen = {}, {}
    with open(path) as fh:
        for line in fh:
            rec = line[:6]
            if rec != "ATOM  " and rec != "HETATM":
                continue
            if rec == "HETATM" and not _is_polymer_resname(line[17:20].strip()):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            name = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21]
            try:
                resseq = int(line[22:26])
                xyz = np.array([float(line[30:38]), float(line[38:46]),
                                float(line[46:54])], dtype=np.float64)
            except ValueError:
                continue
            icode = line[26]
            key = (resseq, icode)
            ch = chains.setdefault(chain, [])
            idx = seen.setdefault(chain, {})
            if key not in idx:
                idx[key] = len(ch)
                ch.append({"resseq": resseq, "icode": icode,
                           "resname": resname, "atoms": {}})
            ch[idx[key]]["atoms"].setdefault(name, xyz)
    return chains


def chain_seq(residues):
    return "".join(AA3_TO_1.get(r["resname"], "X") for r in residues)


def dihedral(p0, p1, p2, p3):
    """返回四点二面角（度）。"""
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = np.cross(b0, b1)
    n2 = np.cross(b1, b2)
    nn1 = np.linalg.norm(n1)
    nn2 = np.linalg.norm(n2)
    if nn1 < 1e-8 or nn2 < 1e-8:
        return float("nan")
    m = np.cross(n1 / nn1, b1 / np.linalg.norm(b1))
    x = np.dot(n1 / nn1, n2 / nn2)
    y = np.dot(m, n2 / nn2)
    return float(math.degrees(math.atan2(y, x)))


# ----------------------------------------------------------------------------- FASTA
def read_designs(fa_path):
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


# ----------------------------------------------------------------------------- 单结构校验
_HYDROGEN_NAMES = None


def _is_hydrogen(atom_name):
    """判断 PDB 原子名是否为氢（覆盖 H / HA / 1HB / 2HG1 / HH11 等写法）。

    PDB 的原子名是 4 列右/左对齐混写的：元素符号在第 1 或第 2 个字符。
    直接 startswith("H") 会漏掉 "1HB"/"2HG" 这类带前导数字的氢，所以这里
    剥掉前导数字再看首字母。
    """
    n = atom_name.strip()
    while n and n[0].isdigit():
        n = n[1:]
    return n.startswith("H") or n.startswith("D")


def contact_stats(pep_res, rec_res, cutoff=IFACE_CUTOFF):
    """肽–受体【重原子】接触：返回 (n_pairs, min_dist)。

    【必须排除氢原子】clash 与接触判据都是针对重原子的。若把氢算进来，
    一个再普通不过的 N-H···O 氢键（H···O 约 1.8-2.0 A）就会被判成
    "穿插"（CLASH_CUTOFF=2.0）。实测症状：本流程第一条产物报告
    min_iface_dist=1.787（其实是 13LEU:O ··· 50LEU:H 的氢键）与
    iface_contacts=359；排除氢后是 min=2.709、contacts=48、clash=0。
    这类误报会让整个 disulfide8 子集全红，且看起来"有数据"，极难察觉。
    """
    A, B = [], []
    for r in pep_res:
        A.extend(v for k, v in r["atoms"].items() if not _is_hydrogen(k))
    for r in rec_res:
        B.extend(v for k, v in r["atoms"].items() if not _is_hydrogen(k))
    if not A or not B:
        return 0, float("nan")
    A = np.asarray(A)
    B = np.asarray(B)
    # 分块避免大内存峰值（115x~900 尚可控，但保持通用）
    n_pairs = 0
    min_d = float("inf")
    for s in range(0, len(A), 256):
        blk = A[s:s + 256]
        d = np.linalg.norm(blk[:, None, :] - B[None, :, :], axis=2)
        n_pairs += int((d < cutoff).sum())
        md = float(d.min())
        if md < min_d:
            min_d = md
    return n_pairs, min_d


def verify_one(row, root, mode):
    """对 11 产出的一行做几何复算，返回扩展 dict。"""
    out = dict(row)
    out["mode"] = mode
    out.update({k: "" for k in REQUIRED})
    pdb = row.get("out_pdb") or ""
    if not pdb or not os.path.exists(pdb):
        out["status_geo"] = "no_pdb"
        return out

    chains = parse_pdb(pdb)
    if len(chains) < 2:
        out["status_geo"] = f"chains={len(chains)}"
        return out
    pep_chain = row.get("pep_chain") or "A"
    rec_chain = row.get("rec_chain") or "B"
    if pep_chain not in chains:
        # 兜底：最短链为肽
        pep_chain = min(chains, key=lambda c: len(chains[c]))
    if rec_chain not in chains or rec_chain == pep_chain:
        rec_chain = max((c for c in chains if c != pep_chain),
                        key=lambda c: len(chains[c]))
    pep, rec = chains[pep_chain], chains[rec_chain]
    out["pep_chain"], out["rec_chain"] = pep_chain, rec_chain

    # ---- 序列一致性（P1 缺陷修复的直接验证）-------------------------------
    tag, sample = row["tag"], int(row["sample"])
    fa = os.path.join(root, "outputs", "mpnn_fixed", tag, "seqs", f"{tag}.fa")
    if os.path.exists(fa):
        designs = read_designs(fa)
        if 1 <= sample <= len(designs):
            want = designs[sample - 1][1]
            got = chain_seq(pep)
            out["seq_match"] = (want == got)
            out["seq_fasta"] = want
            out["seq_pdb"] = got

    # ---- 二硫键：Sg 级 ----------------------------------------------------
    if len(pep) >= 4:
        r3, rL = pep[2], pep[-1]        # 位置 3 与 L
        sg3, sgL = r3["atoms"].get("SG"), rL["atoms"].get("SG")
        cb3, cbL = r3["atoms"].get("CB"), rL["atoms"].get("CB")
        if sg3 is not None and sgL is not None:
            d = float(np.linalg.norm(sg3 - sgL))
            out["sg_sg_dist"] = round(d, 3)
            dih = float("nan")
            if cb3 is not None and cbL is not None:
                dih = dihedral(cb3, sg3, sgL, cbL)
                out["cb_sg_sg_cb"] = round(dih, 2)
            ok_d = d <= SS_SG_SG_MAX
            ok_a = (not math.isnan(dih)) and \
                SS_DIHEDRAL_ABS_MIN <= abs(dih) <= SS_DIHEDRAL_ABS_MAX
            out["disulfide_bonded"] = bool(ok_d and ok_a)
            out["_why"] = ("dist" if not ok_d else "") + ("|dih" if not ok_a else "")
        else:
            out["disulfide_bonded"] = False
            out["_why"] = "no_SG"

    # ---- 误配排查：所有 SG 对 ---------------------------------------------
    sg_atoms = []
    for ci, ch in chains.items():
        for r in ch:
            if AA3_TO_1.get(r["resname"]) == "C":
                sg = r["atoms"].get("SG")
                if sg is not None:
                    sg_atoms.append((ci, r["resseq"], sg))
    n_pairs = 0
    close_pairs = []
    for i in range(len(sg_atoms)):
        for j in range(i + 1, len(sg_atoms)):
            d = float(np.linalg.norm(sg_atoms[i][2] - sg_atoms[j][2]))
            if d <= SS_SG_SG_MAX:
                n_pairs += 1
                close_pairs.append(f"{sg_atoms[i][0]}{sg_atoms[i][1]}-"
                                   f"{sg_atoms[j][0]}{sg_atoms[j][1]}:{d:.2f}")
    out["n_ion_pairs"] = n_pairs
    out["ion_pairs"] = ";".join(close_pairs)
    out["n_cys_total"] = len(sg_atoms)

    # ---- 界面 -------------------------------------------------------------
    n_c, min_d = contact_stats(pep, rec)
    out["iface_contacts"] = n_c
    out["min_iface_dist"] = round(min_d, 3) if min_d != float("inf") else ""
    out["clash_flag"] = bool(min_d < CLASH_CUTOFF) if min_d != float("inf") else False

    # ---- 综合状态 ---------------------------------------------------------
    flags = []
    if out.get("disulfide_bonded") is False and mode == "cyclic":
        flags.append("no_ss")
    # 「额外二硫键」= 除设计的那一对（Cys3–CysL）之外，还有别的 SG–SG 靠得很近。
    # 【曾踩的坑】旧写法是 n_ion_pairs > (1 if disulfide_bonded else 0)：
    # 一旦二面角不达标（disulfide_bonded=False），阈值就掉到 0，于是**设计的那一对
    # 自己被算成"额外"**，报出 extra_ss。实测 15 条 no_ss 全部同时带 extra_ss，
    # 而它们的 n_cys_total 都是 2（肽上只有 Cys3/CysL 两个 Cys），根本不可能有
    # 第二对 —— 这是纯误报，会让人误以为二硫键配错了位点。
    # 正确判据：与设计对之外仍存在 SG–SG ≤ 2.5 Å 的配对。
    # 用真实 resseq 而非 len(pep)：PDB 编号可能不从 1 起（模板移植后尤其如此）。
    designed = (f"{pep_chain}{pep[2]['resseq']}",
                f"{pep_chain}{pep[-1]['resseq']}")
    n_designed_close = 0
    for p in close_pairs:
        left, right = p.split(":")
        a_res, b_res = left.split("-")
        if (a_res, b_res) == designed or (b_res, a_res) == designed:
            n_designed_close += 1
    if out["n_ion_pairs"] > n_designed_close:
        flags.append("extra_ss")
    if out.get("clash_flag"):
        flags.append("clash")
    if out.get("seq_match") is False:
        flags.append("seq_mismatch")
    out["status_geo"] = "ok" if not flags else ",".join(flags)
    return out


# ----------------------------------------------------------------------------- 合并 Phase 2
def load_phase2(mode, root):
    """读 Phase 2 的骨架级校验表，按 tag(=stem) 建索引。"""
    p = os.path.join(root, "outputs", f"verification_template_{mode}.csv")
    if not os.path.exists(p):
        return {}
    d = {}
    with open(p) as fh:
        for r in csv.DictReader(fh):
            d[r["tag"]] = {
                "p2_ca_1_to_L": r.get("ca_1_to_L", ""),
                "p2_ca_3_to_L": r.get("ca_3_to_L", ""),
                "p2_disulfide_plausible": r.get("disulfide_plausible", ""),
                "p2_ring_closure_ok": r.get("ring_closure_ok", ""),
                "p2_plddt_final_mean": r.get("plddt_final_mean", ""),
            }
    return d


# ----------------------------------------------------------------------------- 报告
def summarize(rows):
    n = len(rows)
    ok = [r for r in rows if r.get("status_geo") == "ok"]
    bonded = [r for r in rows if r.get("disulfide_bonded") is True]
    seq_ok = [r for r in rows if r.get("seq_match") is True]
    dg = [r["dG_separated"] for r in rows
          if str(r.get("dG_separated", "")).strip() not in ("", "None")]
    sgs = [r["sg_sg_dist"] for r in rows
           if str(r.get("sg_sg_dist", "")).strip() not in ("", "None")]
    cc = [r["iface_contacts"] for r in rows
          if str(r.get("iface_contacts", "")).strip() not in ("", "None")]
    de = [r["dE_interaction_kcal"] for r in rows
          if str(r.get("dE_interaction_kcal", "")).strip() not in ("", "None")]

    # 后端分布：同一份报告里 openmm 与 rosetta 的行数必须分开计数。
    # 一个后端一个力场，跨后端求平均毫无意义，所以 summary 里显式给出计数，
    # 避免有人把两批数字混在一起算中位数。
    backends = {}
    for r in rows:
        b = (r.get("scoring_backend") or "unknown").strip() or "unknown"
        backends[b] = backends.get(b, 0) + 1

    def stats(v, nd=3):
        if not v:
            return {"n": 0}
        a = np.asarray([float(x) for x in v], dtype=np.float64)
        return {"n": int(a.size), "min": round(float(a.min()), nd),
                "median": round(float(np.median(a)), nd),
                "max": round(float(a.max()), nd)}

    return {
        "n_rows": n,
        "backends": backends,
        "n_geometry_ok": len(ok),
        "n_disulfide_bonded": len(bonded),
        "disulfide_bonded_rate": round(len(bonded) / n, 4) if n else 0.0,
        "n_seq_match": len(seq_ok),
        "sg_sg_dist": stats(sgs),
        "iface_contacts": stats(cc, 1),
        # 两套打分各自独立：dG_separated 只有 rosetta 后端有值，
        # dE_interaction_kcal 只有 openmm 后端有值。缺值时 stats 返回 {"n": 0}。
        "dG_separated": stats(dg, 2),
        "dE_interaction_kcal": stats(de, 2),
    }


def write_md(path, mode, rows, summ, phase2):
    L = []
    L.append(f"# 全原子校验报告 — {mode}\n")
    L.append(f"生成时间(UTC): {__import__('datetime').datetime.utcnow():%Y-%m-%dT%H:%M:%SZ}\n")
    L.append("## 指标口径（两套并列，不可互换）\n")
    L.append("| 指标 | 层级 | 判据 | 来源 |")
    L.append("|---|---|---|---|")
    L.append("| `disulfide_plausible` | Phase 2 **Cα 代理** | Cα3–CαL ≤ 6.5 Å | 脚本 09 |")
    L.append("| `disulfide_bonded` | Phase 3 **Sγ 实测** | SG–SG ≤ 2.5 Å 且 "
             "60° ≤ \\|CB–SG–SG–CB\\| ≤ 120° | 脚本 12 |")
    L.append("")
    L.append("> Phase 2 列仅作粗筛参照，结论以 Phase 3 的 Sγ 几何为准。\n")

    # ---- 后端与打分口径 ---------------------------------------------------
    cnt = {}
    for r in rows:
        b = (r.get("scoring_backend") or "unknown") or "unknown"
        cnt[b] = cnt.get(b, 0) + 1
    L.append("## 打分后端\n")
    L.append("| backend | 行数 | 打分口径 |")
    L.append("|---|---|---|")
    for b, c in sorted(cnt.items()):
        if b == "openmm":
            cap = "amber14-all + GBN2 单点能，`dE_interaction = E_complex − "
            cap += "E_peptide − E_receptor`（**不是**结合自由能）"
        elif b == "rosetta":
            cap = "ref2015/cart_bonded + InterfaceAnalyzer，`dG_separated`"
        else:
            cap = "未标注"
        L.append(f"| {b} | {c} | {cap} |")
    L.append("")
    L.append("> 两个后端的两套数字**不可比、不可合并统计**。"
             "本表若同时出现 openmm 与 rosetta，请分后端阅读。\n")

    L.append("## 汇总\n")
    L.append("| 项 | 值 |")
    L.append("|---|---|")
    for k, v in summ.items():
        L.append(f"| {k} | {v} |")
    L.append("")

    # 与 Phase 2 代理的一致性 2x2 交叉表（按 tag 合并）
    if phase2:
        tt = tf = ft = ff = 0     # 代理/实测: T/T, T/F(假阳性), F/T(假阴性), F/F
        for r in rows:
            p2 = phase2.get(r["tag"], {}).get("p2_disulfide_plausible", "")
            p3 = r.get("disulfide_bonded")
            if p2 == "" or p3 in ("", None):
                continue
            p2b = (p2 == "True")
            p3b = p3 if isinstance(p3, bool) else (str(p3) == "True")
            if p2b and p3b:
                tt += 1
            elif p2b and not p3b:
                tf += 1          # 假阳性：Cα 代理说可行，Sγ 实测不成立
            elif (not p2b) and p3b:
                ft += 1          # 假阴性：Cα 代理说不可行，Sγ 实测成立
            else:
                ff += 1
        L.append("## Cα 代理 vs Sγ 实测 交叉表\n")
        L.append("| | Sγ 成键 | Sγ 未成键 |")
        L.append("|---|---|---|")
        L.append(f"| **Cα 代理判为可行** | {tt} | {tf} |")
        L.append(f"| **Cα 代理判为不可行** | {ft} | {ff} |")
        L.append("")
        L.append(f"- 一致: {tt + ff}；**假阳性**（代理可行 / 实测不可行）: {tf}；"
                 f"**假阴性**（代理不可行 / 实测可行）: {ft}")
        tot = tt + tf + ft + ff
        if tot:
            L.append(f"- 代理整体一致率: {(tt + ff) / tot:.1%}（n={tot}）")
        L.append("")
        L.append("> 假阳性显著 ⇒ Phase 2 的 Cα≤6.5 Å 阈值偏松；"
                 "假阴性显著 ⇒ 阈值偏紧。此表是 Phase 2 结论可靠性的直接检验。")
        L.append("")

    L.append("## 逐条结果\n")
    cols = ["tag", "sample", "scoring_backend", "seq_match", "sg_sg_dist",
            "cb_sg_sg_cb", "cb_sg_sg_cb_post_abs", "disulfide_bonded",
            "n_ion_pairs", "iface_contacts", "min_iface_dist",
            "dE_interaction_kcal", "dG_separated", "dSASA", "hbonds_int",
            "disulfide_topology", "status_geo"]
    L.append("| " + " | ".join(cols) + " |")
    L.append("|" + "---|" * len(cols))
    for r in rows:
        cells = []
        for c in cols:
            v = r.get(c, "")
            if v is None:
                v = ""
            cells.append(str(v))
        L.append("| " + " | ".join(cells) + " |")
    L.append("")
    with open(path, "w") as fh:
        fh.write("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description="全原子产物几何校验（脚本 12）")
    ap.add_argument("--root", default=os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--mode", choices=["cyclic", "linear"], required=True)
    ap.add_argument("--fullatom-root", default=None,
                    help="默认 outputs/fullatom_{mode}")
    ap.add_argument("--log-csv", default=None,
                    help="默认 {fullatom_root}/reconstruction_log.csv")
    ap.add_argument("--out-prefix", default=None,
                    help="默认 outputs/verification_fullatom_{mode}")
    ap.add_argument("--no-dedupe", action="store_true",
                    help="关闭 (tag,sample) 去重（默认保留最后一条，见下）")
    args = ap.parse_args()

    root = os.path.abspath(args.root)
    fa_root = args.fullatom_root or os.path.join(root, "outputs", f"fullatom_{args.mode}")
    log_csv = args.log_csv or os.path.join(fa_root, "reconstruction_log.csv")
    prefix = args.out_prefix or os.path.join(root, "outputs",
                                             f"verification_fullatom_{args.mode}")

    if not os.path.exists(log_csv):
        raise SystemExit(f"找不到 {log_csv}，请先跑脚本 11")
    with open(log_csv) as fh:
        src = list(csv.DictReader(fh))
    if not src:
        raise SystemExit(f"{log_csv} 为空")

    # 只校验实际产出 PDB 的行
    src = [r for r in src if r.get("out_pdb")]

    # 【去重：按 (tag, sample) 保留最后一条】
    # reconstruction_log.csv 是**追加写**的：同一条 (tag, sample) 重跑一次就多一行。
    # 段调试期尤其常见（一次失败 + 一次成功 → 2 行，n_rows 被算成 2）。
    # 输出 PDB 是按 (tag, sample) 定名覆盖写的，所以磁盘上只有一份真实产物，
    # 与它对应的必然是**最后一次**写入的那行。保留最后一条既消除重复计数，
    # 也自然丢弃了失败那次的残留行。
    if not args.no_dedupe:
        keep, dropped = {}, 0
        for r in src:
            key = (r.get("tag"), str(r.get("sample")))
            if key in keep:
                dropped += 1
            keep[key] = r          # 后写覆盖先写
        if dropped:
            print(f"[12] 去重：(tag,sample) 重复 {dropped} 行已丢弃（保留最后一条）",
                  flush=True)
        src = list(keep.values())

    print(f"[12] 待校验 {len(src)} 条（mode={args.mode}）", flush=True)

    phase2 = load_phase2(args.mode, root)
    rows = []
    for i, r in enumerate(src, 1):
        rows.append(verify_one(r, root, args.mode))
        if i % 20 == 0 or i == len(src):
            print(f"  {i}/{len(src)}", flush=True)

    summ = summarize(rows)

    # CSV
    # 列口径：
    #   前段 几何/序列（脚本 12 自算，与后端无关，两后端同口径）
    #   中段 打分（Rosetta 列由脚本 11 写、OpenMM 列由脚本 14 写，互不覆盖）
    #   末段 Phase 2 代理列 + 落盘路径
    # `scoring_backend` 必须紧跟 mode：脱离后端的能量数字没有意义。
    base_cols = ["tag", "stem", "sample", "mode", "scoring_backend",
                 "status", "status_geo",
                 "pep_chain", "rec_chain", "n_peptide", "n_receptor",
                 "seq_match", "seq_fasta", "seq_pdb",
                 "sg_sg_dist", "cb_sg_sg_cb", "disulfide_bonded",
                 "n_ion_pairs", "ion_pairs", "n_cys_total",
                 "iface_contacts", "min_iface_dist", "clash_flag",
                 "receptor_rmsd", "receptor_identity_pct", "graft_mode",
                 "disulfide_topology", "sg_sg_pre", "dih_pre",
                 "cb_sg_sg_cb_post", "cb_sg_sg_cb_post_abs",
                 # --- Rosetta 后端（脚本 11）---
                 "total_score", "fa_rep", "dslf_fa13",
                 "dG_separated", "dSASA", "hbonds_int", "nres_int",
                 # --- OpenMM 后端（脚本 14）---
                 "cyx_applied", "n_hg_removed", "ss_covalent_bond",
                 "n_atoms_system", "n_forces_system",
                 "e_complex_kj", "e_peptide_kj", "e_receptor_kj",
                 "dE_interaction_kj", "dE_interaction_kcal",
                 "n_atoms_peptide", "n_atoms_receptor", "openmm_platform",
                 "wall_sec",
                 "receptor_atoms_set", "receptor_atoms_missing",
                 "p2_ca_1_to_L", "p2_ca_3_to_L", "p2_disulfide_plausible",
                 "p2_ring_closure_ok", "p2_plddt_final_mean",
                 "out_pdb", "error"]
    for r in rows:
        r.update(phase2.get(r["tag"], {}))
        r.pop("_why", None)

    csv_path = prefix + ".csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=base_cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # JSON
    json_path = prefix + ".json"
    with open(json_path, "w") as fh:
        json.dump({"mode": args.mode, "summary": summ, "rows": rows},
                  fh, indent=2, ensure_ascii=False, default=str)

    # MD
    md_path = prefix + ".md"
    write_md(md_path, args.mode, rows, summ, phase2)

    print(f"[12] summary: {json.dumps(summ, ensure_ascii=False)}")
    print(f"[12] wrote: {csv_path}\n[12] wrote: {json_path}\n[12] wrote: {md_path}")

    # 退出码：几何全部 ok 才 0
    bad = [r for r in rows if r.get("status_geo") != "ok"]
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
