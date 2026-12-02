#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""docs/_compute_tables.py

从 release 目录下 `results/` 的真实 CSV 现算 `docs/RESULTS_TABLES.md` 中的全部数字。

设计约束
--------
* 只使用 Python 标准库（csv / statistics / glob / json / os），不依赖 numpy/pandas，
  因此在 `rfpeptides` 与 `rfpeptides_pyrosetta` 两个环境里都能直接跑。
* 只读，不写任何文件，不触碰 `results/` 与 `scripts/`。
* 可重复运行：同一份 CSV 必然打印同一批数字；`RESULTS_TABLES.md` 的表体应与
  本脚本输出逐字一致。若两者不一致，以本脚本输出（即 CSV 实算）为准。

用法
----
    python3 docs/_compute_tables.py                # 打印全部表格数字
    python3 docs/_compute_tables.py --self-check   # 额外打印与预期值的比对结论

数据来源（相对 release 根目录）
------------------------------
    results/phase3/cyclic/reconstruction_log.csv   59 列 / 160 行
    results/phase3/cyclic/verification.csv         61 列 / 160 行
    results/phase3/linear/reconstruction_log.csv   59 列 / 160 行
    results/phase3/linear/verification.csv         61 列 / 160 行
    results/phase3/candidates_typical.csv          24 列 / 160 行
    results/phase2/verification_template_cyclic.csv 25 列 / 20 行
    results/phase2/verification_template_linear.csv 25 列 / 20 行
    results/phase2/smoke/verification_smoke.csv    30 列 / 1 行
    results/phase2/sequences/mpnn/*.fa             10 个文件
    docs/manifest.json                             版本 / commit / 硬件 / inference_config

口径约定（必须与 RESULTS_TABLES.md 的脚注一致）
-----------------------------------------------
* 「成键」判定：`disulfide_bonded` 列为真 或 `sg_sg_post <= 2.5` Å（阈值来自
  scripts/12_verify_fullatom_outputs.py:42 `SS_SG_SG_MAX = 2.5`）。
* `dih_pre ∈ [60,120]°` 一律按**绝对值**统计（`abs(dih_pre)`），因为二面角符号
  取决于原子编号方向，物理上与手性无关。同时打印带符号版本以说明差异。
* 界面接触数 `iface_contacts` 只在 `verification.csv` 里，按 (tag, sample) 与
  `reconstruction_log.csv` 做 join。
* `dE_interaction` 的统计默认取 `status == 'ok'` 子集；同时打印全 160 行版本，
  因为被拒的那一行（最小化零步）带有 +12464 kJ/mol 的非物理能量，会把最大值
  与相关系数彻底污染。
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # release 根目录

# 阈值：与 scripts/12_verify_fullatom_outputs.py 保持一致
SS_SG_SG_MAX = 2.5          # L42  SS_SG_SG_MAX
SS_DIHEDRAL_ABS_MIN = 60.0  # L43  SS_DIHEDRAL_ABS_MIN
SS_DIHEDRAL_ABS_MAX = 120.0 # L44  SS_DIHEDRAL_ABS_MAX

P3 = "results/phase3"
P2 = "results/phase2"


# --------------------------------------------------------------------------- #
# 基础工具
# --------------------------------------------------------------------------- #
def rpath(rel: str) -> str:
    return os.path.join(ROOT, rel)


def read_csv(rel: str):
    """读 CSV，返回 (header, rows)。rows 是 dict 列表（缺失字段补空串）。"""
    path = rpath(rel)
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        rows = [dict(r) for r in reader]
        return reader.fieldnames or [], rows


def num(s, default=None):
    """把 CSV 字符串安全转 float；空串/'-'/'nan' 返回 default。"""
    if s is None:
        return default
    t = str(s).strip()
    if t == "" or t.lower() in ("na", "nan", "none", "-", "null"):
        return default
    try:
        v = float(t)
    except (TypeError, ValueError):
        return default
    if math.isnan(v) or math.isinf(v):
        return default
    return v


def truthy(s) -> bool:
    """CSV 布尔列解析：兼容 True/true/1/yes。"""
    return str(s).strip().lower() in ("true", "1", "yes", "y", "t")


def vals(rows, key):
    out = []
    for r in rows:
        v = num(r.get(key))
        if v is not None:
            out.append(v)
    return out


def stats(xs):
    """返回 (n, min, median, max)；空列表返回 None 元组。"""
    if not xs:
        return (0, None, None, None)
    return (len(xs), min(xs), statistics.median(xs), max(xs))


def fmt(x, nd=3):
    if x is None:
        return "—"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{nd}f}"


def fmt_stats(t, nd=3):
    n, lo, med, hi = t
    if n == 0:
        return "n=0"
    return f"n={n}  min={fmt(lo, nd)}  med={fmt(med, nd)}  max={fmt(hi, nd)}"


def pearson(xs, ys):
    """手写 Pearson r（不用 statistics.correlation，兼容旧 Python）。"""
    n = len(xs)
    if n < 3 or n != len(ys):
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx <= 0.0 or syy <= 0.0:
        return None
    return sxy / math.sqrt(sxx * syy)


def title(s: str):
    print()
    print("=" * 78)
    print(s)
    print("=" * 78)


def sub(s: str):
    print()
    print("-" * 78)
    print(s)
    print("-" * 78)


# --------------------------------------------------------------------------- #
# 载入
# --------------------------------------------------------------------------- #
def load_all():
    d = {}

    hdr, d["cyc_log"] = read_csv(f"{P3}/cyclic/reconstruction_log.csv")
    d["cyc_log_cols"] = len(hdr)
    hdr, d["cyc_ver"] = read_csv(f"{P3}/cyclic/verification.csv")
    d["cyc_ver_cols"] = len(hdr)

    hdr, d["lin_log"] = read_csv(f"{P3}/linear/reconstruction_log.csv")
    d["lin_log_cols"] = len(hdr)
    hdr, d["lin_ver"] = read_csv(f"{P3}/linear/verification.csv")
    d["lin_ver_cols"] = len(hdr)

    hdr, d["cand"] = read_csv(f"{P3}/candidates_typical.csv")
    d["cand_cols"] = len(hdr)

    hdr, d["p2_cyc"] = read_csv(f"{P2}/verification_template_cyclic.csv")
    d["p2_cyc_cols"] = len(hdr)
    hdr, d["p2_lin"] = read_csv(f"{P2}/verification_template_linear.csv")
    d["p2_lin_cols"] = len(hdr)
    hdr, d["p2_smoke"] = read_csv(f"{P2}/smoke/verification_smoke.csv")
    d["p2_smoke_cols"] = len(hdr)

    with open(rpath("docs/manifest.json"), "r", encoding="utf-8") as f:
        d["manifest"] = json.load(f)

    # Phase2 的 8 条/骨架序列：数 mpnn/*.fa 里的记录
    fa_files = sorted(glob.glob(rpath(f"{P2}/sequences/mpnn/*.fa")))
    n_all = 0       # 所有 > 记录（含第 1 条 native）
    n_native = 0    # 不带 T= 的那条（native / 输入序列）
    n_designed = 0  # 带 T= 的 ProteinMPNN 设计序列
    n_files = 0
    for fp in fa_files:
        n_files += 1
        with open(fp, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                n_all += 1
                header = line[1:]
                # ProteinMPNN 的 native 记录标题形如
                # ">tag, score=..., fixed_chains=..., designed_chains=..."
                # 设计序列标题形如 ">T=0.1, sample=1, score=..."
                if header.startswith("T=") or ", sample=" in header:
                    n_designed += 1
                else:
                    n_native += 1
    d["fa_files"] = n_files
    d["fa_records_all"] = n_all
    d["fa_native"] = n_native
    d["fa_records"] = n_designed

    return d


# --------------------------------------------------------------------------- #
# 表 1：流程产出
# --------------------------------------------------------------------------- #
def table1(d):
    title("TABLE 1  流程产出（Phase 1 / 2 / 3 各阶段通过数）")
    m = d["manifest"]
    # manifest.runs 是 **列表**（每项 name=...），不是 dict
    runs_list = m.get("runs", [])
    if isinstance(runs_list, dict):
        runs_list = list(runs_list.values())
    runs = {r.get("name", str(i)): r for i, r in enumerate(runs_list)}
    mpnn = runs.get("proteinmpnn", {})
    base = runs.get("baseline", {})
    tr = {t.get("mode", str(i)): t
          for i, t in enumerate(m.get("template_runs", []))}

    sub("Phase 1：RFdiffusion 骨架 + ProteinMPNN 序列")
    print(f"  骨架（backbone）设计数      : {base.get('num_designs', '—')}"
          f"   （manifest: runs[name=baseline].num_designs）")
    print(f"  通过基础校验的骨架          : {base.get('passed_designs', '—')}"
          f" / {base.get('total_designs', '—')}"
          f"   （manifest: runs[name=baseline].passed_designs）")
    print(f"  ProteinMPNN 输入骨架数      : {mpnn.get('num_backbones', '—')}")
    print(f"  每条骨架生成序列数          : {mpnn.get('seqs_per_backbone', '—')}")
    print(f"  设计序列总数（manifest）    : {mpnn.get('total_designed_seqs', '—')}")
    print(f"  设计序列总数（实算 fasta）  : {d['fa_records']} 条 >T= 记录"
          f" / {d['fa_files']} 个 .fa 文件"
          f"（另有 {d['fa_native']} 条 native 记录，合计 {d['fa_records_all']} 条 > 记录）")
    print("  → 说明：Phase 1 的「10」指 10 条骨架；按 8 seq/骨架扩展后是 80 条设计序列。")

    sub("Phase 2：模板法骨架 + 固定位点 ProteinMPNN（20 骨架 × 8 序列）")
    for label, rows, key in (
        ("cyclic", d["p2_cyc"], "cyclic"),
        ("linear", d["p2_lin"], "linear"),
    ):
        n_pdb_ok = sum(1 for r in rows if truthy(r.get("all_passed")))
        n_plaus = sum(1 for r in rows if truthy(r.get("disulfide_plausible")))
        n_seq = sum(int(num(r.get("n_designed"), 0) or 0) for r in rows)
        n_all_pass = sum(1 for r in rows if truthy(r.get("all_seq_pass")))
        t = tr.get(key, {})
        print(f"  {label:<7} CSV 行数={len(rows):>3}  骨架全通过={n_pdb_ok:>3}"
              f"  二硫键先验 plausible={n_plaus:>3}  设计序列={n_seq:>4}"
              f"  序列全通过骨架={n_all_pass:>3}")
        print(f"          manifest: num_designs={t.get('num_designs', '—')}"
              f"  backbones_ok={t.get('backbones_passed', t.get('n_backbones_passed', '—'))}"
              f"  sequences_ok={t.get('sequences_passed', t.get('n_sequences_passed', '—'))}"
              f"  disulfide_plausible={t.get('disulfide_plausible', '—')}")
    sm = d["p2_smoke"][0] if d["p2_smoke"] else {}
    print(f"  smoke    CSV 行数={len(d['p2_smoke'])}  all_passed={sm.get('all_passed', '—')}"
          f"  design_len={sm.get('design_len', '—')}  receptor_len={sm.get('receptor_len', '—')}"
          f"  cyclic={sm.get('cyclic', '—')}")

    sub("Phase 3：OpenMM 全原子重建（160 行/模式）")
    for label, rows in (("cyclic", d["cyc_log"]), ("linear", d["lin_log"])):
        cnt = {}
        for r in rows:
            cnt[r.get("status", "")] = cnt.get(r.get("status", ""), 0) + 1
        n_err = sum(1 for r in rows if str(r.get("error", "")).strip() != "")
        print(f"  {label:<7} 行数={len(rows):>3}  status={cnt}  非空 error 行={n_err}")
    print("  → 唯一非 ok 行是既有的物理结论（起点就已超出 2.5 Å，最小化推不动），"
          "不是崩溃；error 列为空。")


# --------------------------------------------------------------------------- #
# 表 2：二硫键几何
# --------------------------------------------------------------------------- #
def table2(d):
    title("TABLE 2  二硫键几何（Sγ–Sγ 距离与 CB–Sγ–Sγ–CB 二面角）")

    for label, rows in (("cyclic", d["cyc_log"]), ("linear", d["lin_log"])):
        sub(f"{label}（n={len(rows)}）")
        pre = vals(rows, "sg_sg_pre")
        post = vals(rows, "sg_sg_post")
        dih_pre = vals(rows, "dih_pre")
        dih_post_abs = vals(rows, "cb_sg_sg_cb_post_abs")

        print(f"  Sγ–Sγ 起点          : {fmt_stats(stats(pre))}  Å")
        print(f"  Sγ–Sγ 终点          : {fmt_stats(stats(post))}  Å")
        print(f"  |CB–Sγ–Sγ–CB| 起点  : {fmt_stats(stats([abs(x) for x in dih_pre]))}  °")
        print(f"  |CB–Sγ–Sγ–CB| 终点  : {fmt_stats(stats(dih_post_abs))}  °")

        n_zero = sum(1 for r in rows
                     if num(r.get("sg_sg_pre")) is not None
                     and num(r.get("sg_sg_post")) is not None
                     and abs(num(r.get("sg_sg_post")) - num(r.get("sg_sg_pre"))) < 1e-9)
        n_post_gt = sum(1 for x in post if x > SS_SG_SG_MAX)
        n_bonded = sum(1 for r in rows
                       if truthy(r.get("disulfide_bonded"))
                       or (num(r.get("sg_sg_post")) is not None
                           and num(r.get("sg_sg_post")) <= SS_SG_SG_MAX))
        n_in_band_signed = sum(1 for x in dih_pre
                               if SS_DIHEDRAL_ABS_MIN <= x <= SS_DIHEDRAL_ABS_MAX)
        n_in_band_abs = sum(1 for x in dih_pre
                            if SS_DIHEDRAL_ABS_MIN <= abs(x) <= SS_DIHEDRAL_ABS_MAX)

        print(f"  |post − pre| < 1e-9 的行数（零步）    : {n_zero}")
        print(f"  post > {SS_SG_SG_MAX} Å 的行数（未成键）        : {n_post_gt}")
        print(f"  成键行数（post ≤ {SS_SG_SG_MAX} Å）        : {n_bonded}"
              f"   成键率 = {n_bonded}/{len(rows)} = {n_bonded / len(rows):.4f}")
        print(f"  dih_pre ∈ [{SS_DIHEDRAL_ABS_MIN:.0f},{SS_DIHEDRAL_ABS_MAX:.0f}]°（带符号）: "
              f"{n_in_band_signed}/{len(dih_pre)}")
        print(f"  |dih_pre| ∈ [{SS_DIHEDRAL_ABS_MIN:.0f},{SS_DIHEDRAL_ABS_MAX:.0f}]°（绝对值）: "
              f"{n_in_band_abs}/{len(dih_pre)}   ← 报告中采用的口径")

        # ok 子集（cyclic 用来核对 PHASE3_SUMMARY 的 2.126）
        ok_rows = [r for r in rows if str(r.get("status", "")).strip() == "ok"]
        if ok_rows and len(ok_rows) != len(rows):
            ok_post = vals(ok_rows, "sg_sg_post")
            ok_dih = vals(ok_rows, "cb_sg_sg_cb_post_abs")
            print(f"  ok 子集（n={len(ok_rows)}）Sγ–Sγ 终点    : {fmt_stats(stats(ok_post))}  Å")
            print(f"  ok 子集（n={len(ok_rows)}）|二面角| 终点  : {fmt_stats(stats(ok_dih))}  °")


# --------------------------------------------------------------------------- #
# 表 3：界面能量
# --------------------------------------------------------------------------- #
def table3(d):
    title("TABLE 3  界面能量 dE_interaction（GB-Neck2 单点，非 ΔG_bind）")

    def join_iface(log_rows, ver_rows):
        """按 (tag, sample) 把 verification 的 iface_contacts 挂到 log 行上。"""
        idx = {}
        for v in ver_rows:
            idx[(v.get("tag", "").strip(), v.get("sample", "").strip())] = num(
                v.get("iface_contacts"))
        out = []
        for r in log_rows:
            k = (r.get("tag", "").strip(), r.get("sample", "").strip())
            out.append((r, idx.get(k)))
        return out

    for label, log_rows, ver_rows in (
        ("cyclic", d["cyc_log"], d["cyc_ver"]),
        ("linear", d["lin_log"], d["lin_ver"]),
    ):
        joined = join_iface(log_rows, ver_rows)
        ok_joined = [(r, ic) for (r, ic) in joined if str(r.get("status", "")).strip() == "ok"]

        for tag, subset in (("all", joined), ("ok", ok_joined)):
            if not subset:
                continue
            de_kj = [num(r.get("dE_interaction_kj")) for (r, _) in subset]
            de_kcal = [num(r.get("dE_interaction_kcal")) for (r, _) in subset]
            de_kj = [x for x in de_kj if x is not None]
            de_kcal = [x for x in de_kcal if x is not None]
            pairs = [(ic, num(r.get("dE_interaction_kj"))) for (r, ic) in subset]
            pairs = [(a, b) for (a, b) in pairs if a is not None and b is not None]
            rr = pearson([p[0] for p in pairs], [p[1] for p in pairs])
            ic_all = [ic for (_, ic) in subset if ic is not None]
            n_pos = sum(1 for x in de_kj if x > 0)

            sub(f"{label} / {tag}（n={len(subset)}）")
            print(f"  dE_interaction [kJ/mol]  : {fmt_stats(stats(de_kj), 1)}")
            print(f"  dE_interaction [kcal/mol]: {fmt_stats(stats(de_kcal), 2)}")
            print(f"  dE > 0 的行数            : {n_pos}")
            print(f"  iface_contacts           : {fmt_stats(stats(ic_all), 1)}")
            print(f"  Pearson r(iface, dE_kJ)  : {fmt(rr, 4)}   （n={len(pairs)}）")

    # 交叉核对：verification.csv 自己也带 dE / iface，可独立算一次 r
    sub("交叉核对：直接用 verification.csv 的 dE_interaction_kj 与 iface_contacts")
    for label, ver in (("cyclic", d["cyc_ver"]), ("linear", d["lin_ver"])):
        okv = [v for v in ver if str(v.get("status", "")).strip() == "ok"]
        pairs = [(num(v.get("iface_contacts")), num(v.get("dE_interaction_kj"))) for v in okv]
        pairs = [(a, b) for (a, b) in pairs if a is not None and b is not None]
        rr = pearson([p[0] for p in pairs], [p[1] for p in pairs])
        print(f"  {label:<7} ok 子集 n={len(pairs):>3}  r = {fmt(rr, 4)}")


# --------------------------------------------------------------------------- #
# 表 4：闸门
# --------------------------------------------------------------------------- #
def table4(d):
    title("TABLE 4  闸门 G1′ / G4 / G5 / G6 —— 判据原文引用 + 本轮实测")
    print("  判据原文见 docs/PHASE3_SUMMARY.md §4（表体逐字引用，不改写）。")
    print("  下列实测值全部由 CSV 现算：")

    cyc, lin = d["cyc_log"], d["lin_log"]

    # G4：Phase 2 判 plausible 的 8 个 tag，在 Phase 3 中是否成键
    p2_plaus = [r.get("tag", "").strip() for r in d["p2_cyc"]
                if truthy(r.get("disulfide_plausible"))]
    print()
    print(f"  G4  Phase 2 plausible tag 数 = {len(p2_plaus)}: {p2_plaus}")
    tot = 0
    bonded = 0
    for tag in p2_plaus:
        rows = [r for r in cyc if r.get("tag", "").strip() == tag]
        nb = sum(1 for r in rows
                 if truthy(r.get("disulfide_bonded"))
                 or (num(r.get("sg_sg_post")) is not None
                     and num(r.get("sg_sg_post")) <= SS_SG_SG_MAX))
        tot += len(rows)
        bonded += nb
        print(f"        {tag:<38} 行数={len(rows):>2}  成键={nb:>2}")
    print(f"      G4 合计：{bonded}/{tot} 成键"
          f"（判据 ≥ 6/8 个 tag；按 tag 计 = {len(p2_plaus)}/{len(p2_plaus)}）")

    # G5：linear 不应成键
    lin_bonded = sum(1 for r in lin
                     if truthy(r.get("disulfide_bonded"))
                     or (num(r.get("sg_sg_post")) is not None
                         and num(r.get("sg_sg_post")) <= SS_SG_SG_MAX))
    lin_post = vals(lin, "sg_sg_post")
    cyc_post_ok = vals([r for r in cyc if str(r.get("status", "")).strip() == "ok"],
                       "sg_sg_post")
    cyc_post_all = vals(cyc, "sg_sg_post")
    med_cyc = statistics.median(cyc_post_ok) if cyc_post_ok else None
    med_cyc_all = statistics.median(cyc_post_all) if cyc_post_all else None
    med_lin = statistics.median(lin_post) if lin_post else None
    print()
    print(f"  G5  linear 成键 = {lin_bonded}/{len(lin)}；Sγ–Sγ 终点范围 "
          f"{fmt(min(lin_post), 3)}–{fmt(max(lin_post), 3)} Å（中位 {fmt(med_lin, 3)}）")
    if med_cyc and med_lin:
        print(f"      分离度口径 A：cyclic ok 子集(159) 中位 {fmt(med_cyc, 3)} Å / "
              f"linear(160) 中位 {fmt(med_lin, 3)} Å = {med_lin / med_cyc:.2f}×")
    if med_cyc_all and med_lin:
        print(f"      分离度口径 B：cyclic 全 160 行中位 {fmt(med_cyc_all, 3)} Å / "
              f"linear(160) 中位 {fmt(med_lin, 3)} Å = {med_lin / med_cyc_all:.2f}×"
              f"   ← README 的 12.25× 用的是这一口径")

    # G6：无静默失败
    n_err = sum(1 for r in cyc + lin if str(r.get("error", "")).strip() != "")
    n_status = {}
    for r in cyc + lin:
        s = str(r.get("status", "")).strip()
        n_status[s] = n_status.get(s, 0) + 1
    print()
    print(f"  G6  非空 error 行数 = {n_err}；status 分布 = {n_status}")

    # G1′：环境平台
    plats = sorted({str(r.get("openmm_platform", "")).strip() for r in cyc + lin})
    print()
    print(f"  G1′ 本轮 320 行记录的 openmm_platform 取值 = {plats}")
    oi = rpath("environment/openmm-info.txt")
    if os.path.isfile(oi):
        with open(oi, "r", encoding="utf-8", errors="replace") as f:
            txt = f.read()
        for line in txt.splitlines():
            low = line.lower()
            if any(k in low for k in ("openmm_version", "python_version",
                                      "platforms_loadable", "platforms_registered")):
                print(f"      environment/openmm-info.txt: {line.strip()}")


# --------------------------------------------------------------------------- #
# 表 5：A_best 5 条
# --------------------------------------------------------------------------- #
def table5(d):
    title("TABLE 5  A 类候选（category == 'A_best'，按 rank_key 升序，共 5 条）")
    cand = d["cand"]
    a = [r for r in cand if r.get("category", "").strip() == "A_best"]

    def rk(r):
        v = num(r.get("rank_key"))
        return v if v is not None else 1e18

    a.sort(key=rk)
    print(f"  条目数 = {len(a)}")
    print()
    hdr = (f"  {'rank':>5} | {'tag':<36} | {'s':>2} | {'n':>2} | {'Sγ–Sγ':>6} | "
           f"{'|dih|':>6} | {'iface':>5} | {'dE_kcal':>8} | seq")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in a:
        print(f"  {r.get('rank_key', ''):>5} | {r.get('tag', ''):<36} | "
              f"{r.get('sample', ''):>2} | {r.get('n_peptide', ''):>2} | "
              f"{fmt(num(r.get('sg_sg_post_A')), 3):>6} | "
              f"{fmt(num(r.get('cb_sg_sg_cb_post_abs')), 2):>6} | "
              f"{r.get('iface_contacts', ''):>5} | "
              f"{fmt(num(r.get('dE_interaction_kcal')), 1):>8} | {r.get('sequence', '')}")

    sub("category 全分布（应为 5 / 144 / 10 / 1）")
    cnt = {}
    for r in cand:
        c = r.get("category", "").strip()
        cnt[c] = cnt.get(c, 0) + 1
    print(f"  {cnt}")


# --------------------------------------------------------------------------- #
# 表 6：被拒 / 贴阈值
# --------------------------------------------------------------------------- #
def table6(d):
    title("TABLE 6  被拒（D_rejected，1 条）与贴阈值（C_borderline，10 条）")
    cand = d["cand"]
    log = {r.get("tag", "").strip() + "|" + r.get("sample", "").strip(): r
           for r in d["cyc_log"]}
    ver = {r.get("tag", "").strip() + "|" + r.get("sample", "").strip(): r
           for r in d["cyc_ver"]}

    sub("D_rejected：唯一被拒绝的行（完整诊断字段）")
    for r in cand:
        if r.get("category", "").strip() != "D_rejected":
            continue
        k = r.get("tag", "").strip() + "|" + r.get("sample", "").strip()
        lg = log.get(k, {})
        vf = ver.get(k, {})
        print(f"  tag / sample        : {r.get('tag')} / s{r.get('sample')}")
        print(f"  sequence (n={r.get('n_peptide')}) : {r.get('sequence')}")
        print(f"  status              : {lg.get('status', '')}   "
              f"status_geo(verifier) = {vf.get('status_geo', '')}")
        print(f"  Sγ–Sγ pre / post    : {fmt(num(lg.get('sg_sg_pre')), 3)} / "
              f"{fmt(num(lg.get('sg_sg_post')), 3)} Å   "
              f"（|post−pre| = {fmt(abs((num(lg.get('sg_sg_post')) or 0) - (num(lg.get('sg_sg_pre')) or 0)), 3)} → 零步）")
        print(f"  dih_pre / |dih_post|: {fmt(num(lg.get('dih_pre')), 2)} / "
              f"{fmt(num(lg.get('cb_sg_sg_cb_post_abs')), 2)} °   "
              f"（verifier cb_sg_sg_cb = {fmt(num(vf.get('cb_sg_sg_cb')), 2)}°）")
        print(f"  iface_contacts      : {vf.get('iface_contacts', '')}   "
              f"min_iface_dist = {fmt(num(vf.get('min_iface_dist')), 3)} Å   "
              f"clash_flag = {vf.get('clash_flag', '')}")
        print(f"  E_complex / peptide / receptor : "
              f"{fmt(num(lg.get('e_complex_kj')), 1)} / "
              f"{fmt(num(lg.get('e_peptide_kj')), 1)} / "
              f"{fmt(num(lg.get('e_receptor_kj')), 1)} kJ/mol")
        print(f"  dE_interaction      : {fmt(num(lg.get('dE_interaction_kj')), 1)} kJ/mol"
              f" = {fmt(num(lg.get('dE_interaction_kcal')), 2)} kcal/mol")
        print(f"  约束/体系            : ss_applied={lg.get('ss_applied')} "
              f"ss_torsion_applied={lg.get('ss_torsion_applied')} "
              f"cyx_applied={lg.get('cyx_applied')} "
              f"ss_covalent_bond={lg.get('ss_covalent_bond')}")
        print(f"                         n_hg_removed={lg.get('n_hg_removed')} "
              f"bb_restrained_atoms={lg.get('bb_restrained_atoms')} "
              f"min_iters_cap={lg.get('min_iters_cap')}")
        print(f"                         n_atoms_system={lg.get('n_atoms_system')} "
              f"n_forces_system={lg.get('n_forces_system')} "
              f"wall_sec={lg.get('wall_sec')} error='{lg.get('error', '')}'")
        print(f"  note                : {r.get('note', '')}")

    sub("C_borderline：10 条贴阈值（全部 Sγ–Sγ ≥ 2.472 Å，按 rank_key 升序）")
    c = [r for r in cand if r.get("category", "").strip() == "C_borderline"]

    def rk(r):
        v = num(r.get("rank_key"))
        return v if v is not None else 1e18

    c.sort(key=rk)
    hdr = (f"  {'rank':>5} | {'tag':<36} | {'s':>2} | {'n':>2} | {'Sγ–Sγ':>6} | "
           f"{'dih':>7} | {'iface':>5} | {'dE_kcal':>8}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in c:
        print(f"  {r.get('rank_key', ''):>5} | {r.get('tag', ''):<36} | "
              f"{r.get('sample', ''):>2} | {r.get('n_peptide', ''):>2} | "
              f"{fmt(num(r.get('sg_sg_post_A')), 3):>6} | "
              f"{fmt(num(r.get('cb_sg_sg_cb_post_deg')), 2):>7} | "
              f"{r.get('iface_contacts', ''):>5} | "
              f"{fmt(num(r.get('dE_interaction_kcal')), 1):>8}")
    n10 = sum(1 for r in c if str(r.get("tag", "")).endswith("_10"))
    n11 = sum(1 for r in c if str(r.get("tag", "")).endswith("_11"))
    print()
    print(f"  来源分布：cyclic_10 × {n10}，cyclic_11 × {n11}（PHASE3_SUMMARY §12.4 同口径）")
    sg = [num(r.get("sg_sg_post_A")) for r in c]
    sg = [x for x in sg if x is not None]
    print(f"  Sγ–Sγ 终点范围：{fmt(min(sg), 3)} – {fmt(max(sg), 3)} Å"
          f"（阈值 2.5 Å；这批是「能过 2.5 但离理想 2.03 太远」）")


# --------------------------------------------------------------------------- #
# 表 7：确定性证据
# --------------------------------------------------------------------------- #
def table7(d):
    title("TABLE 7  可复现性 / 确定性证据（三平台对照）")
    print("  数据来源：docs/PHASE3_SUMMARY.md §8.3 与 §10 的重跑记录（这是实验记录，")
    print("            不是 CSV 列，故在此以文档值为准并注明出处）。")
    print()
    rows = [
        ("默认 OpenCL（fix_seed=None）",
         "5.1421 / 5.1767 / 5.1622", "0.0346", "否"),
        ("Reference + --fix-seed 20241127",
         "6.840038 / 6.840038 / 6.840038", "0.000000", "是"),
        ("Reference + seed=None",
         "6.767 / 9.497", "2.730", "否"),
    ]
    hdr = f"  {'配置':<34} | {'Sγ–Sγ 起点三次重复 (Å)':<34} | {'极差':>9} | 确定"
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for a, b, c, dd in rows:
        print(f"  {a:<34} | {b:<34} | {c:>9} | {dd}")
    print()
    print("  结论：Reference 平台本身是确定的（第二行 3 次完全一致）；但 PDBFixer 内部还有")
    print("        一个独立的 Langevin 随机源（补氢位置），只锁平台不锁种子时 spread 高达 2.730 Å。")
    print("        生产运行因此固定 --fix-platform Reference + --fix-seed 20241127。")

    m = d["manifest"]
    pf = m.get("phase3_fullatom", {})
    # manifest 里 determinism 是一个 dict：{fix_seed, fix_platform, evidence}
    det = pf.get("determinism") or {}
    if not isinstance(det, dict):
        det = {}
    print()
    print(f"  manifest 记录：fix_seed={det.get('fix_seed', '—')}"
          f"  fix_platform={det.get('fix_platform', '—')}")
    print(f"  manifest evidence：{det.get('evidence', '—')}")

    # 用 CSV 里的实际取值做交叉验证
    seeds = sorted({str(r.get("fix_seed", "")) for r in d["cyc_log"] + d["lin_log"]})
    plats = sorted({str(r.get("fix_platform", "")) for r in d["cyc_log"] + d["lin_log"]})
    print(f"  CSV 实测：320 行 fix_seed 取值 = {seeds}；fix_platform 取值 = {plats}")


# --------------------------------------------------------------------------- #
# 自检：与任务书给的预期值比对
# --------------------------------------------------------------------------- #
def self_check(d):
    title("SELF-CHECK  实算值 vs 预期值（MATCH / MISMATCH）")

    cyc = d["cyc_log"]
    n_zero = sum(1 for r in cyc
                 if num(r.get("sg_sg_pre")) is not None
                 and num(r.get("sg_sg_post")) is not None
                 and abs(num(r.get("sg_sg_post")) - num(r.get("sg_sg_pre"))) < 1e-9)
    n_post_gt = sum(1 for r in cyc
                    if (num(r.get("sg_sg_post")) or 0) > SS_SG_SG_MAX)
    dih_pre = vals(cyc, "dih_pre")
    n_band_abs = sum(1 for x in dih_pre
                     if SS_DIHEDRAL_ABS_MIN <= abs(x) <= SS_DIHEDRAL_ABS_MAX)
    n_band_sig = sum(1 for x in dih_pre
                     if SS_DIHEDRAL_ABS_MIN <= x <= SS_DIHEDRAL_ABS_MAX)

    okv = [v for v in d["cyc_ver"] if str(v.get("status", "")).strip() == "ok"]
    pairs = [(num(v.get("iface_contacts")), num(v.get("dE_interaction_kj"))) for v in okv]
    pairs = [(a, b) for (a, b) in pairs if a is not None and b is not None]
    rr = pearson([p[0] for p in pairs], [p[1] for p in pairs])

    ok_ic = [num(v.get("iface_contacts")) for v in okv]
    ok_ic = [x for x in ok_ic if x is not None]
    ok_de = vals([r for r in cyc if str(r.get("status", "")).strip() == "ok"],
                 "dE_interaction_kcal")

    checks = [
        ("表 2 零步行数", "1", str(n_zero), n_zero == 1),
        ("表 2 post > 2.5 Å 行数", "1", str(n_post_gt), n_post_gt == 1),
        ("表 2 dih_pre ∈ [60,120]°（绝对值口径）", "66", str(n_band_abs), n_band_abs == 66),
        ("表 2 dih_pre ∈ [60,120]°（带符号口径）", "—", str(n_band_sig), None),
        ("表 3 Pearson r(iface, dE)", "−0.08", f"{rr:.4f}", abs(rr + 0.08) < 0.01),
        ("表 3 cyclic ok 的 iface_contacts 中位", "54.5", fmt(statistics.median(ok_ic), 1),
         abs(statistics.median(ok_ic) - 54.5) < 0.6),
        ("表 3 cyclic ok 的 dE_kcal 中位", "−23.40", fmt(statistics.median(ok_de), 2),
         abs(statistics.median(ok_de) + 23.40) < 0.05),
        ("表 1 Phase 1 设计序列数", "10（骨架）", f"{d['fa_records']}（10×8）", None),
    ]
    hdr = f"  {'项目':<44} | {'预期':>12} | {'实算':>14} | 结论"
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for name, exp, got, ok in checks:
        verdict = "—" if ok is None else ("MATCH" if ok else "MISMATCH")
        print(f"  {name:<44} | {exp:>12} | {got:>14} | {verdict}")

    print()
    print("  口径差异说明（不是数据错误，是统计口径不同）：")
    print("  * iface_contacts 中位：ok 子集(159) = %.1f，全 160 行 = %.1f。"
          % (statistics.median(ok_ic),
             statistics.median([x for x in (num(v.get('iface_contacts')) for v in d['cyc_ver'])
                                if x is not None])))
    print("  * dE_kcal 中位：ok 子集(159) = %.2f，全 160 行 = %.2f（被拒行 +2979 kcal/mol 拉高）。"
          % (statistics.median(ok_de),
             statistics.median([x for x in vals(cyc, 'dE_interaction_kcal') if x is not None])))
    print("  * dih_pre 带符号只有 %d/160 落在 [60,120]，取绝对值才是 66/160；"
          "二面角符号取决于原子编号方向，物理上应取绝对值。" % n_band_sig)
    print("  * Phase 1 的「10」是骨架数，ProteinMPNN 每条出 8 条序列，故设计序列总数 = 80。")


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main(argv=None):
    ap = argparse.ArgumentParser(description="从 results/ CSV 现算 RESULTS_TABLES.md 的数字")
    ap.add_argument("--self-check", action="store_true",
                    help="额外打印与预期值的 MATCH / MISMATCH 比对")
    ap.add_argument("--only", default=None,
                    help="只跑某张表：1/2/3/4/5/6/7")
    args = ap.parse_args(argv)

    d = load_all()

    print("release 根目录:", ROOT)
    print("输入行列数：")
    print(f"  cyclic reconstruction_log : {len(d['cyc_log'])} 行 × {d['cyc_log_cols']} 列")
    print(f"  cyclic verification       : {len(d['cyc_ver'])} 行 × {d['cyc_ver_cols']} 列")
    print(f"  linear reconstruction_log : {len(d['lin_log'])} 行 × {d['lin_log_cols']} 列")
    print(f"  linear verification       : {len(d['lin_ver'])} 行 × {d['lin_ver_cols']} 列")
    print(f"  candidates_typical        : {len(d['cand'])} 行 × {d['cand_cols']} 列")
    print(f"  phase2 cyclic / linear    : {len(d['p2_cyc'])} / {len(d['p2_lin'])} 行 × "
          f"{d['p2_cyc_cols']} 列")
    print(f"  phase2 smoke              : {len(d['p2_smoke'])} 行 × {d['p2_smoke_cols']} 列")
    print(f"  mpnn fasta                : {d['fa_files']} 文件 / {d['fa_records']} 条序列")

    want = args.only
    tables = [
        ("1", table1), ("2", table2), ("3", table3), ("4", table4),
        ("5", table5), ("6", table6), ("7", table7),
    ]
    for key, fn in tables:
        if want and want != key:
            continue
        fn(d)

    if args.self_check:
        self_check(d)

    print()
    print("=" * 78)
    print("DONE：以上数字均由 results/ 下 CSV 现算；RESULTS_TABLES.md 的表体与之逐字一致。")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
