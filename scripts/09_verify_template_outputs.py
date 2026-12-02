#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
GGC + 可变长度 + C 模板环肽: 产物校验 (Stage 3)

校验两个层级:

A. FASTA 级 (逐条 ProteinMPNN 序列)
   1. 序列以 'GGC' 开头
   2. 序列以 'C' 结尾
   3. 总长 16 <= L <= 25
   4. 中间段 seq[3:-1] 全部属于 20 种标准氨基酸, 且不含 'C'
   5. N = L - 4 且 12 <= N <= 21

B. PDB 级 (逐条 RFdiffusion 骨架)
   6. 链 A 残基数 == 对应 FASTA 长度
   7. 链 B 残基数 == 115 (GABARAP)
   8. 链 A 首尾 CA 距离 (cyclic 模式应 < 5.7 A, 对应肽键环闭合)
   9. CA3 与 CA_L 距离, 并给出 disulfide_plausible = (d <= 6.5 A)
      注意: 骨架来自 poly-Gly, 没有 SG 原子, 无法直接算 Sg-Sg (~2.05 A),
      因此该列是代理指标, 仅用于排筛, 不等于二硫键已成立。
  10. .trb 存在, 且 config.contigmap.contigs 含 '16-25'

用法:
    python scripts/09_verify_template_outputs.py \
        --mpnn-root outputs/mpnn_fixed \
        --pdb-root  outputs/templated_cyclic \
        --out-prefix outputs/verification_template_cyclic
"""

import argparse
import csv
import glob
import json
import os
import pickle
import sys

import numpy as np

STD20 = set("ACDEFGHIKLMNPQRSTVWY")
EXPECT_RECEPTOR_LEN = 115          # GABARAP A3-117 -> 115 残基
RING_CLOSURE_MAX = 5.7             # 相邻 CA 3.8 A 的 1.5 倍
DISULFIDE_CA_MAX = 6.5             # 对应 Sg-Sg ~2.05 A 的 CA-CA 上限 (经验)


def parse_pdb(path):
    """返回 {chain: [(resseq, icode, atom, xyz), ...]}, 只取 ATOM。"""
    out = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            ch = line[21]
            atom = line[12:16].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                resseq = int(line[22:26])
            except ValueError:
                continue
            out.setdefault(ch, []).append((resseq, line[26], atom, xyz))
    return out


def chain_ca(path, chain):
    """按残基出现顺序返回该链的 CA 坐标列表。

    注意: 不能"遇到任一原子就登记残基键, 再判 atom=='CA'"。残基内 N 排在
    CA 之前, 那样会在 N 处就把该残基登记进 seen, 后续 CA 永远被跳过,
    结果恒为空列表 (实际踩过, 导致 ca_1_to_L / ca_3_to_L 全为 None)。
    这里改为: 首次见到某残基键时占位保序, 遇到 CA 时填值。
    """
    recs = parse_pdb(path).get(chain, [])
    order, ca_map = [], {}
    for resseq, icode, atom, xyz in recs:
        key = (resseq, icode)
        if key not in ca_map:
            order.append(key)
            ca_map[key] = None
        if atom == "CA" and ca_map[key] is None:
            ca_map[key] = xyz
    return [ca_map[k] for k in order if ca_map[k] is not None]


def chain_len(path, chain):
    recs = parse_pdb(path).get(chain, [])
    return len({(r[0], r[1]) for r in recs})


def read_fasta(path):
    """返回 [(header, seq), ...], 跳过由 MPNN 附带的 native 序列行。

    ProteinMPNN 的 .fa 结构:
        第 1 条记录 header 不含 'T=' -> 输入骨架的 native 序列 (全 G)
        其后每条 header 含 'T=' -> 真正采样出的 designed 序列
    本脚本只校验 designed 记录。
    """
    recs, hdr = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, seq))
                hdr, seq = line, ""
            elif hdr is not None:
                seq += line.strip()
    if hdr is not None:
        recs.append((hdr, seq))
    return [(h, s) for h, s in recs if "T=" in h]


def check_seq(seq):
    """FASTA 级 5 条规则。返回 (check dict, 失败列表)。"""
    checks = {}
    checks["starts_with_GGC"] = seq[:3] == "GGC"
    checks["ends_with_C"] = seq[-1:] == "C"
    checks["len_in_16_25"] = 16 <= len(seq) <= 25
    mid = seq[3:-1]
    checks["mid_len_12_21"] = 12 <= len(mid) <= 21
    checks["mid_all_std20"] = all(a in STD20 for a in mid)
    checks["mid_has_no_C"] = "C" not in mid
    failed = [k for k, v in checks.items() if not v]
    return checks, failed


def verify_bundle(tag, pdb_path, trb_path, fasta_path, mode="cyclic"):
    row = {"tag": tag, "mode": mode}
    failed = []

    # ---------- PDB 级 ----------
    if not os.path.exists(pdb_path):
        return None, ["pdb_missing"]

    cas_a = chain_ca(pdb_path, "A")
    len_a = chain_len(pdb_path, "A")
    len_b = chain_len(pdb_path, "B")

    row["pdb_chainA_len"] = len_a
    row["pdb_chainB_len"] = len_b
    row["pdb_len_in_16_25"] = 16 <= len_a <= 25
    row["receptor_len_115"] = len_b == EXPECT_RECEPTOR_LEN
    if not row["pdb_len_in_16_25"]:
        failed.append("pdb_len_in_16_25")
    if not row["receptor_len_115"]:
        failed.append("receptor_len_115")

    # CA1-CAL 环闭合: 仅对 cyclic 模式是硬性判据。
    # linear 模式本身就是开口线性链, 期望 CA1-CAL 很大 (~25-35 A),
    # 因此只观测记录, 不计入失败项, 否则 linear 对照永远 0/20。
    if len(cas_a) >= 2:
        d_term = float(np.linalg.norm(np.array(cas_a[0]) - np.array(cas_a[-1])))
        row["ca_1_to_L"] = round(d_term, 3)
        row["ring_closure_ok"] = d_term < RING_CLOSURE_MAX
        if mode == "cyclic" and not row["ring_closure_ok"]:
            failed.append("ring_closure_ok")
    else:
        row["ca_1_to_L"] = None
        row["ring_closure_ok"] = False
        if mode == "cyclic":
            failed.append("ring_closure_ok")

    if len(cas_a) >= 4:
        # CA3 = 索引 2, CA_L = 索引 -1
        d_3L = float(np.linalg.norm(np.array(cas_a[2]) - np.array(cas_a[-1])))
        row["ca_3_to_L"] = round(d_3L, 3)
        row["disulfide_plausible"] = d_3L <= DISULFIDE_CA_MAX
    else:
        row["ca_3_to_L"] = None
        row["disulfide_plausible"] = False

    # ---------- trb 级 ----------
    row["trb_exists"] = os.path.exists(trb_path)
    row["contigs_ok"] = False
    if row["trb_exists"]:
        try:
            with open(trb_path, "rb") as fh:
                trb = pickle.load(fh)
            contigs = str(trb.get("config", {}).get("contigmap", {}).get("contigs", ""))
            row["contigs"] = contigs
            row["contigs_ok"] = "16-25" in contigs
            plddt = trb.get("plddt")
            if hasattr(plddt, "shape"):
                final = plddt[-1] if plddt.ndim == 2 else plddt
                row["plddt_final_mean"] = round(float(np.mean(final)), 4)
        except Exception as exc:                      # noqa: BLE001
            row["trb_error"] = f"{type(exc).__name__}: {exc}"
    if not row["trb_exists"]:
        failed.append("trb_exists")
    elif not row["contigs_ok"]:
        failed.append("contigs_ok")

    # ---------- FASTA 级 ----------
    if not fasta_path or not os.path.exists(fasta_path):
        row["fasta_exists"] = False
        failed.append("fasta_exists")
        return row, failed

    row["fasta_exists"] = True
    designs = read_fasta(fasta_path)
    row["n_designed"] = len(designs)
    if not designs:
        failed.append("n_designed")
        return row, failed

    per_seq_fail = []
    lens = []
    for hdr, seq in designs:
        _, f = check_seq(seq)
        lens.append(len(seq))
        if f:
            per_seq_fail.append({"header": hdr[:60], "failed": f, "seq": seq})

    row["len_min"] = min(lens)
    row["len_max"] = max(lens)
    row["n_seq_all_pass"] = len(designs) - len(per_seq_fail)
    row["n_seq_failed"] = len(per_seq_fail)
    row["example_seq"] = designs[0][1]
    row["all_seq_pass"] = not per_seq_fail
    if per_seq_fail:
        failed.append("all_seq_pass")
        row["first_failure"] = json.dumps(per_seq_fail[0], ensure_ascii=False)

    # FASTA 长度必须与 PDB 链长一致
    row["fasta_len_matches_pdb"] = all(n == len_a for n in lens)
    if not row["fasta_len_matches_pdb"]:
        failed.append("fasta_len_matches_pdb")

    row["all_passed"] = not failed
    row["failed_checks"] = ";".join(failed)
    return row, failed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mpnn-root", required=True, help="outputs/mpnn_fixed 目录")
    ap.add_argument("--pdb-root", required=True, help="outputs/templated_cyclic 或 templated_linear")
    ap.add_argument("--out-prefix", required=True, help="输出前缀, 如 outputs/verification_template_cyclic")
    ap.add_argument("--mode", default="cyclic", choices=["cyclic", "linear"])
    args = ap.parse_args()

    mode = args.mode
    pdb_files = sorted(
        p for p in glob.glob(os.path.join(args.pdb_root, "*.pdb")) if "/traj/" not in p
    )
    if not pdb_files:
        print(f"未找到骨架: {args.pdb_root}", file=sys.stderr)
        return 2

    rows, all_failed = [], []
    for pdb in pdb_files:
        stem = os.path.splitext(os.path.basename(pdb))[0]
        tag = f"{mode}_{stem}"
        trb = pdb[:-4] + ".trb"
        fasta = os.path.join(args.mpnn_root, tag, "seqs", f"{tag}.fa")
        row, failed = verify_bundle(tag, pdb, trb, fasta, mode=mode)
        if row is None:
            row = {"tag": tag, "all_passed": False, "failed_checks": ";".join(failed)}
        rows.append(row)
        all_failed.extend((tag, f) for f in failed)

    if not rows:
        print("无可校验对象", file=sys.stderr)
        return 2

    # ---------- CSV ----------
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    csv_path = args.out_prefix + ".csv"
    os.makedirs(os.path.dirname(csv_path) or ".", exist_ok=True)
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # ---------- JSON ----------
    json_path = args.out_prefix + ".json"
    with open(json_path, "w") as fh:
        json.dump({"mode": mode, "rows": rows}, fh, indent=2, ensure_ascii=False)

    # ---------- Markdown ----------
    n_pass = sum(1 for r in rows if r.get("all_passed"))
    n_seq = sum(r.get("n_designed", 0) for r in rows)
    n_seq_pass = sum(r.get("n_seq_all_pass", 0) for r in rows)
    disul = sum(1 for r in rows if r.get("disulfide_plausible"))
    d3l = [r["ca_3_to_L"] for r in rows if r.get("ca_3_to_L") is not None]
    d1l = [r["ca_1_to_L"] for r in rows if r.get("ca_1_to_L") is not None]

    md = []
    md.append(f"# GGC 模板环肽校验报告 — {mode} 模式\n")
    md.append("## 汇总\n")
    md.append("| 指标 | 数值 |")
    md.append("|---|---|")
    md.append(f"| 骨架总数 | {len(rows)} |")
    md.append(f"| 骨架全部通过 | {n_pass}/{len(rows)} |")
    md.append(f"| designed 序列总数 | {n_seq} |")
    md.append(f"| 序列全部合规 | {n_seq_pass}/{n_seq} |")
    md.append(f"| disulfide_plausible (CA3-CAL <= {DISULFIDE_CA_MAX} A) | {disul}/{len(rows)} |")
    if d3l:
        md.append(f"| CA3-CAL 距离 min/median/max | "
                  f"{min(d3l):.2f} / {float(np.median(d3l)):.2f} / {max(d3l):.2f} A |")
    if d1l:
        md.append(f"| CA1-CAL 距离 min/median/max | "
                  f"{min(d1l):.2f} / {float(np.median(d1l)):.2f} / {max(d1l):.2f} A |")
    md.append("")
    md.append("> `disulfide_plausible` 是基于 CA-CA 距离的**代理指标**。"
              "骨架由 poly-Gly 生成, 不含 SG 原子, 因此无法直接计算 Sg-Sg (~2.05 A); "
              "真正判定二硫键需下游侧链重建。")
    md.append("")
    if mode == "cyclic":
        md.append("> **判据语义 (cyclic 主模式)**: `ring_closure_ok` 要求 "
                  f"CA1-CAL < {RING_CLOSURE_MAX} A, 是**硬性失败项**; "
                  f"`disulfide_plausible` 要求 CA3-CAL <= {DISULFIDE_CA_MAX} A, "
                  "为**观测性指标**, 不参与通过判定 (主模式环化由肽键闭环承担, "
                  "Cys3-CysL 二硫键为可选加固)。")
    else:
        md.append("> **判据语义 (linear 对照)**: 本模式刻意不加 `inference.cyclic`, "
                  "肽链 1-L 天然开口, 因此 CA1-CAL 预期为 25-35 A, "
                  "`ring_closure_ok` **只作观测记录, 不计入失败项**; "
                  "`disulfide_plausible` 同理仅为观测列。"
                  "linear 组存在的意义是给出\"不环化\"的长度/序列基线对照。")
    md.append("")
    md.append("## 逐条明细\n")
    md.append("| tag | L | CA1-CAL | CA3-CAL | 二硫可行 | 序列合规 | 通过 | 失败项 |")
    md.append("|---|---|---|---|---|---|---|---|")
    for r in rows:
        md.append("| {} | {} | {} | {} | {} | {}/{} | {} | {} |".format(
            r.get("tag", ""),
            r.get("pdb_chainA_len", ""),
            r.get("ca_1_to_L", ""),
            r.get("ca_3_to_L", ""),
            "Y" if r.get("disulfide_plausible") else "N",
            r.get("n_seq_all_pass", 0), r.get("n_designed", 0),
            "PASS" if r.get("all_passed") else "FAIL",
            r.get("failed_checks", "") or "-",
        ))
    md.append("")

    if all_failed:
        md.append("## 失败明细\n")
        for tag, f in all_failed[:60]:
            md.append(f"- `{tag}`: {f}")
        md.append("")

    md_path = args.out_prefix + ".md"
    with open(md_path, "w") as fh:
        fh.write("\n".join(md) + "\n")

    print(f"CSV  -> {csv_path}")
    print(f"JSON -> {json_path}")
    print(f"MD   -> {md_path}")
    print(f"骨架通过 {n_pass}/{len(rows)}, 序列通过 {n_seq_pass}/{n_seq}, "
          f"disulfide_plausible {disul}/{len(rows)}")
    return 0 if n_pass == len(rows) and n_seq_pass == n_seq else 1


if __name__ == "__main__":
    sys.exit(main())
