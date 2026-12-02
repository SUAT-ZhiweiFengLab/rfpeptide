#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
RFpeptides GABARAP 环肽基线产物验证

对每个设计检查:
  1. .pdb 与 .trb 文件同时存在且非空
  2. .trb 为 pickle dict, 含 config/plddt/device/time 等预期键
  3. 推理确实发生在 GPU (trb['device'] 含 NVIDIA)
  4. 新设计链 (A) 残基数落在 contigs 声明的 12-18 区间 -> 证明环肽长度约束被遵守
  5. 靶点链 (B) 残基数 = 115 (7zkr_GABARAP 链 A 3-117, +2 偏移后的范围)
  6. 环化生效 (config.inference.cyclic == True, cyc_chains == 'a')
  7. hotspot 生效 (config.ppi.hotspot_res 含 6 个位点)
  8. Cα 首尾距离 (环闭合几何合理性, 仅记录不强判)
  9. 骨架为 poly-Gly (序列尚未由 ProteinMPNN 赋值)

用法:
  python scripts/05_verify_outputs.py --dir outputs/baseline --out-prefix outputs/verification
"""
import argparse
import csv
import glob
import json
import os
import pickle
import sys

import numpy as np


def parse_pdb_chains(pdb_path):
    """返回 {chain_id: [(resseq, icode, atom, xyz), ...]} 只取 ATOM 且 altloc 为空或 A"""
    chains = {}
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            atom = line[12:16].strip()
            chain = line[21]
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            chains.setdefault(chain, []).append((resseq, icode, atom, xyz))
    return chains


def summarize_chain(records):
    res = {}
    for resseq, icode, atom, xyz in records:
        res.setdefault((resseq, icode), {})[atom] = xyz
    keys = sorted(res)
    ca = [res[k]["CA"] for k in keys if "CA" in res[k]]
    return {
        "n_res": len(keys),
        "first_res": f"{keys[0][0]}{keys[0][1]}" if keys else "",
        "last_res": f"{keys[-1][0]}{keys[-1][1]}" if keys else "",
        "n_ca": len(ca),
        "ca": ca,
    }


def verify_one(pdb_path, trb_path, expect_min_len=12, expect_max_len=18,
               expect_receptor_len=115, expect_hotspots=6):
    row = {"stem": os.path.splitext(os.path.basename(pdb_path))[0]}
    checks = []

    row["pdb_bytes"] = os.path.getsize(pdb_path) if os.path.exists(pdb_path) else 0
    row["trb_bytes"] = os.path.getsize(trb_path) if os.path.exists(trb_path) else 0
    checks.append(("pdb_exists", row["pdb_bytes"] > 0))
    checks.append(("trb_exists", row["trb_bytes"] > 0))

    trb = {}
    if row["trb_bytes"] > 0:
        try:
            with open(trb_path, "rb") as fh:
                trb = pickle.load(fh)
            checks.append(("trb_is_pickle_dict", isinstance(trb, dict)))
        except Exception as exc:  # noqa: BLE001
            checks.append(("trb_is_pickle_dict", False))
            row["trb_error"] = f"{type(exc).__name__}: {exc}"

    if isinstance(trb, dict):
        needed = {"config", "plddt", "device", "time"}
        checks.append(("trb_has_required_keys", needed.issubset(trb.keys())))
        dev = str(trb.get("device", ""))
        row["device"] = dev
        checks.append(("ran_on_gpu", "NVIDIA" in dev.upper()))
        plddt = trb.get("plddt")
        if hasattr(plddt, "shape"):
            row["plddt_shape"] = "x".join(str(x) for x in plddt.shape)
            final = plddt[-1] if plddt.ndim == 2 else plddt
            row["plddt_final_mean"] = round(float(np.mean(final)), 4)
            row["plddt_final_min"] = round(float(np.min(final)), 4)
            row["plddt_final_max"] = round(float(np.max(final)), 4)
            checks.append(("plddt_present", True))
        else:
            checks.append(("plddt_present", False))
        row["runtime_sec"] = round(float(trb.get("time", -1)), 2)

        cfg = trb.get("config") or {}
        try:
            inf = cfg["inference"]
            cyclic = bool(inf.get("cyclic", False))
            cyc_chains = str(inf.get("cyc_chains", ""))
            row["cyclic"] = cyclic
            row["cyc_chains"] = cyc_chains
            checks.append(("cyclic_enabled", cyclic))
            checks.append(("cyc_chain_is_a", cyc_chains == "a"))
        except Exception:  # noqa: BLE001
            checks.append(("cyclic_enabled", False))
            checks.append(("cyc_chain_is_a", False))

        try:
            hs = cfg["ppi"]["hotspot_res"]
            row["n_hotspots"] = len(hs)
            row["hotspots"] = ";".join(str(h) for h in hs)
            checks.append(("hotspots_configured",
                           len(hs) == expect_hotspots))
        except Exception:  # noqa: BLE001
            row["n_hotspots"] = 0
            checks.append(("hotspots_configured", False))

        try:
            row["input_pdb"] = str(cfg["inference"]["input_pdb"])
        except Exception:  # noqa: BLE001
            pass
        try:
            row["contigs"] = str(cfg["contigmap"]["contigs"])
        except Exception:  # noqa: BLE001
            pass

    # ---- PDB 几何 ----
    if row["pdb_bytes"] > 0:
        chains = parse_pdb_chains(pdb_path)
        row["chains"] = "".join(sorted(chains))
        info = {c: summarize_chain(r) for c, r in chains.items()}
        row["n_chains"] = len(info)
        checks.append(("has_2_chains", len(info) == 2))

        # 设计链 = 残基少的那条 (环肽); 受体 = 残基多的
        if info:
            order = sorted(info.items(), key=lambda kv: kv[1]["n_res"])
            design_chain, design_info = order[0]
            row["design_chain"] = design_chain
            row["design_len"] = design_info["n_res"]
            checks.append(("design_len_in_range",
                           expect_min_len <= design_info["n_res"] <= expect_max_len))
            if len(order) > 1:
                rec_chain, rec_info = order[-1]
                row["receptor_chain"] = rec_chain
                row["receptor_len"] = rec_info["n_res"]
                checks.append(("receptor_len_ok",
                               rec_info["n_res"] == expect_receptor_len))

            # 环闭合: 首尾 Cα 距离
            ca = design_info["ca"]
            if len(ca) >= 2:
                d = float(np.linalg.norm(np.array(ca[0]) - np.array(ca[-1])))
                row["ca_terminal_dist"] = round(d, 3)
                # 3.8 Å 为相邻 Cα 标准距离; 环闭合应同量级 (放宽到 1.5x)
                checks.append(("ring_closure_plausible", d < 5.7))
            row["n_ca_total"] = sum(v["n_ca"] for v in info.values())

        # poly-Gly 检查: 仅针对新设计链(环肽)。
        # run_inference.py 只把扩散区域写成 GLY(7), 受体/热点链保留原始序列,
        # 因此对整份 PDB 断言 poly-Gly 是错误的。
        per_chain_resnames = {}
        with open(pdb_path) as fh:
            for line in fh:
                if line.startswith("ATOM"):
                    per_chain_resnames.setdefault(line[21], set()).add(
                        line[17:20].strip())
        row["resnames_per_chain"] = "|".join(
            f"{ch}:{','.join(sorted(s))}"
            for ch, s in sorted(per_chain_resnames.items()))
        if "design_chain" in row:
            dr = per_chain_resnames.get(row["design_chain"], set())
            row["design_resnames"] = ";".join(sorted(dr))
            checks.append(("design_chain_poly_gly", dr == {"GLY"}))
            if "receptor_chain" in row:
                rr = per_chain_resnames.get(row["receptor_chain"], set())
                row["receptor_n_resname_types"] = len(rr)
                checks.append(("receptor_keeps_real_seq",
                               len(rr) > 1 and rr != {"GLY"}))
        else:
            checks.append(("design_chain_poly_gly", False))

    row["checks_passed"] = sum(1 for _, ok in checks if ok)
    row["checks_total"] = len(checks)
    row["all_passed"] = all(ok for _, ok in checks)
    row["failed_checks"] = ";".join(n for n, ok in checks if not ok)
    return row, checks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="含 *_[0-9].pdb 的目录")
    ap.add_argument("--out-prefix", default="outputs/verification")
    args = ap.parse_args()

    pdbs = sorted(p for p in glob.glob(os.path.join(args.dir, "*.pdb"))
                  if "_traj" not in os.path.basename(p))
    if not pdbs:
        print(f"[ERROR] 未在 {args.dir} 找到 .pdb", file=sys.stderr)
        return 2

    rows = []
    detail = {}
    for pdb in pdbs:
        trb = os.path.splitext(pdb)[0] + ".trb"
        row, checks = verify_one(pdb, trb)
        rows.append(row)
        detail[row["stem"]] = checks
        status = "PASS" if row["all_passed"] else "FAIL"
        print(f"[{status}] {row['stem']}  "
              f"design_len={row.get('design_len')}  "
              f"plddt={row.get('plddt_final_mean')}  "
              f"device={row.get('device','')[:34]}"
              + (f"  failed={row['failed_checks']}" if not row["all_passed"] else ""))

    os.makedirs(os.path.dirname(args.out_prefix) or ".", exist_ok=True)

    # CSV
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    preferred = ["stem", "all_passed", "checks_passed", "checks_total",
                 "failed_checks", "design_chain", "design_len", "receptor_chain",
                 "receptor_len", "n_ca_total", "ca_terminal_dist",
                 "plddt_final_mean", "plddt_final_min", "plddt_final_max",
                 "design_resnames", "receptor_n_resname_types",
                 "cyclic", "cyc_chains", "n_hotspots", "hotspots",
                 "device", "runtime_sec", "contigs", "input_pdb",
                 "pdb_bytes", "trb_bytes", "plddt_shape", "chains", "n_chains"]
    fields = [f for f in preferred if f in fields] + \
             [f for f in fields if f not in preferred]
    csv_path = args.out_prefix + ".csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    # Markdown
    n_pass = sum(1 for r in rows if r["all_passed"])
    md = ["# GABARAP 环肽基线产物验证报告", ""]
    md.append(f"- 输入目录: `{args.dir}`")
    md.append(f"- 设计数量: {len(rows)}")
    md.append(f"- 全部检查通过: **{n_pass} / {len(rows)}**")
    md.append("")
    md.append("## 逐设计结果")
    md.append("")
    md.append("| 设计 | 结果 | 环肽长度 | 受体长度 | 首尾Cα距离(Å) | 平均pLDDT | 运行(秒) |")
    md.append("|---|---|---|---|---|---|---|")
    for r in rows:
        md.append("| {} | {} | {} | {} | {} | {} | {} |".format(
            r["stem"],
            "PASS" if r["all_passed"] else "FAIL",
            r.get("design_len", "-"),
            r.get("receptor_len", "-"),
            r.get("ca_terminal_dist", "-"),
            r.get("plddt_final_mean", "-"),
            r.get("runtime_sec", "-"),
        ))
    md.append("")
    md.append("## 检查项明细")
    md.append("")
    for stem, checks in detail.items():
        md.append(f"### {stem}")
        for name, ok in checks:
            md.append(f"- {'PASS' if ok else 'FAIL'} `{name}`")
        md.append("")
    md_path = args.out_prefix + ".md"
    with open(md_path, "w") as fh:
        fh.write("\n".join(md))

    summary = {
        "input_dir": os.path.abspath(args.dir),
        "n_designs": len(rows),
        "n_all_passed": n_pass,
        "rows": rows,
    }
    json_path = args.out_prefix + ".json"
    with open(json_path, "w") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False, default=str)

    print()
    print(f"写出: {csv_path}")
    print(f"写出: {md_path}")
    print(f"写出: {json_path}")
    return 0 if n_pass == len(rows) else 1


if __name__ == "__main__":
    sys.exit(main())
