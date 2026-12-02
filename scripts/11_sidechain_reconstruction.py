#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11_sidechain_reconstruction.py — GGC+N+C 模板环肽的全原子侧链重建（PyRosetta 后端）

Phase 3 主重建器（Rosetta 分支）。纯几何层已抽到 scripts/fullatom_common.py，
本文件只保留「输入装配 + PyRosetta 操作」两部分，因此：

  * --dry-run 只跑解析/比对/移植几何，不需要 PyRosetta（也不 import 它）
  * 与脚本 14（OpenMM 后端）共享同一份输入解析与几何判据，杜绝口径漂移

修复了用户示例脚本的 5 处缺陷：

  缺陷1  parse_fasta 取第一条记录 -> 拿到的是 MPNN 附带 native 全 Gly 序列
         修正：只保留 header 含 "T=" 的设计记录（与脚本 09 同规则）
  缺陷2  路径缺 mode 前缀 -> 真实为 outputs/mpnn_fixed/{mode}_{stem}/seqs/{mode}_{stem}.fa
         修正：tag = f"{mode}_{stem}"
  缺陷3  只 PackRotamers 不最小化主链 -> poly-Gly 骨架 CB 靠几何推导, fa_rep 会爆
         修正：FastRelax + MoveMap(主链加坐标约束/侧链放开)
  缺陷4  无二硫键约束 -> Cys3/CysL 各转各的 rotamer, Sg-Sg 十几 A
         修正：AtomPairConstraint(SG-SG) + 2 x DihedralConstraint(CB-SG-SG-CB)
  缺陷5  按 20 个 PDB 循环 -> 忽略每骨架 8 条设计
         修正：stem x sample 双层循环, 每 mode 160 个复合物

另有计划阶段发现的两个新事实：
  事实A  受体链(链B, GABARAP 115 残基)同样只有 N/CA/C/O -> 界面能量无从计算
         处置：从 7zkr_GABARAP.pdb 晶体链 A 移植侧链(Kabsch 叠加), 而非 de novo 重建
  事实B  晶体链 A 编号 3-117 vs 输出链 B 编号 ~20-134, 非简单偏移
         处置：用序列比对(BLOSUM62 NW)建立残基映射, 不用残基序号

【极重要】PyRosetta 默认 -ignore_zero_occupancy true, 而 RFdiffusion 输出的肽链
occupancy 全为 0.00 —— 不显式设为 false 会把整条肽链静默丢掉。

用法
  # 纯几何预检（不需要 PyRosetta，可先验证解析/比对/移植逻辑）
  python scripts/11_sidechain_reconstruction.py --mode cyclic --dry-run --samples 1

  # 8/20 子集（先跑这个）
  python scripts/11_sidechain_reconstruction.py --mode cyclic --subset disulfide8 --samples all

  # 全量
  python scripts/11_sidechain_reconstruction.py --mode cyclic --samples all
  python scripts/11_sidechain_reconstruction.py --mode linear --samples all
"""
import argparse
import csv
import os
import sys
import time

import numpy as np

# 公共纯 numpy 层：常量、解析、比对、移植、几何判据全部来自这里。
# 用 insert(0) 保证脚本被任意 cwd 调用时都能 import 到同目录的模块。
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fullatom_common import (  # noqa: E402
    AA1_TO_3,
    SS_DIHEDRAL_IDEAL,
    SS_SG_SG_IDEAL,
    build_jobs,
    dihedral,
    graft_receptor,
    parse_pdb_chains,
    pick_chains,
    validate_peptide,
)


# ----------------------------------------------------------------------------- PyRosetta 辅助
def _xyz(res, name):
    """把 rosetta 的 xyzVector 转成 numpy 数组，供 common.dihedral 使用。

    二面角符号约定必须与脚本 12 一致，所以这里不调用
    rosetta.core.scoring.dihedral，而是统一走 common.dihedral。
    """
    v = res.xyz(name)
    return np.array([v.x, v.y, v.z], dtype=np.float64)


# ----------------------------------------------------------------------------- PyRosetta 层
def pyrosetta_layer(job, graft, args, crystal_path):
    """在给定骨架上建侧链、加二硫键约束、relax、界面打分。返回 (pose, metrics)。"""
    import pyrosetta
    from pyrosetta import rosetta
    from pyrosetta.rosetta.core.scoring import ScoreType
    from pyrosetta.rosetta.protocols.relax import FastRelax
    from pyrosetta.rosetta.protocols.minimization_packing import PackRotamersMover
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        InitializeFromCommandline, RestrictToRepacking, IncludeCurrent,
    )
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.scoring.constraints import (
        AtomPairConstraint, DihedralConstraint,
    )
    from pyrosetta.rosetta.core.scoring import func
    from pyrosetta.rosetta.core.id import AtomID
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover

    pose = pyrosetta.pose_from_pdb(job["pdb"])
    pep_chain, rec_chain = job["pep_chain"], job["rec_chain"]
    nres = pose.total_residue()

    # 残基索引：链 -> pose 序号列表
    idx = {}
    for i in range(1, nres + 1):
        c = pose.pdb_info().chain(i)
        idx.setdefault(c, []).append(i)
    pep_idx = idx[pep_chain]

    # ---- 1) 受体侧链移植 ---------------------------------------------------
    rec_idx = idx[rec_chain]
    n_set, n_missing = 0, 0
    for (local_j, cry_res, side) in graft["cells"]:
        if local_j >= len(rec_idx):
            continue
        pi = rec_idx[local_j]
        # 身份若不一致，先 mutate
        want3 = cry_res["resname"]
        if pose.residue(pi).name3() != want3:
            rosetta.core.pose.mutate_residue(pose, pi, want3, True)
        res = pose.residue(pi)
        for aname, xyz in side.items():
            ai = res.atom_index(aname) if res.has(aname) else 0
            if ai:
                pose.set_xyz(AtomID(ai, pi),
                             rosetta.numeric.xyzVector_double_t(*xyz))
                n_set += 1
            else:
                n_missing += 1

    # ---- 2) 肽链身份覆盖（修复缺陷3 的身份部分）----------------------------
    seq = job["seq"]
    for k, aa1 in enumerate(seq):
        pi = pep_idx[k]
        want3 = AA1_TO_3[aa1]
        if pose.residue(pi).name3() != want3:
            rosetta.core.pose.mutate_residue(pose, pi, want3, True)

    # ---- 3) 二硫键约束（修复缺陷4）----------------------------------------
    ss_report = {"applied": False, "sg_sg_pre": None, "dih_pre": None}
    cys_first, cys_last = pep_idx[2], pep_idx[-1]      # 1-based: 3 与 L
    if args.mode == "cyclic" or args.force_disulfide:
        r1, r2 = pose.residue(cys_first), pose.residue(cys_last)
        if r1.has("SG") and r2.has("SG"):
            sg1, sg2 = _xyz(r1, "SG"), _xyz(r2, "SG")
            d = float(np.linalg.norm(sg1 - sg2))
            dih = dihedral(_xyz(r1, "CB"), sg1, sg2, _xyz(r2, "CB"))
            ss_report["sg_sg_pre"] = round(d, 3)
            ss_report["dih_pre"] = round(dih, 2) if dih == dih else None

            cst = rosetta.core.scoring.constraints.ConstraintSet()
            A1 = AtomID(r1.atom_index("SG"), cys_first)
            A2 = AtomID(r2.atom_index("SG"), cys_last)
            f_ap = func.HarmonicFunc(SS_SG_SG_IDEAL, 0.05)
            cst.add_constraint(AtomPairConstraint(A1, A2, f_ap))
            for sign in (1.0, -1.0):
                f_d = func.CircularHarmonicFunc(
                    np.deg2rad(sign * SS_DIHEDRAL_IDEAL), np.deg2rad(5.0))
                cst.add_constraint(DihedralConstraint(
                    AtomID(r1.atom_index("CB"), cys_first), A1, A2,
                    AtomID(r2.atom_index("CB"), cys_last), f_d))
            pose.add_constraints(cst)
            ss_report["applied"] = True
            ss_report["n_constraints"] = cst.size()

    # ---- 4) 打包 + FastRelax（修复缺陷3 的主链部分）------------------------
    sf = pyrosetta.create_score_function("ref2015")

    tf = TaskFactory()
    tf.push_back(InitializeFromCommandline())
    tf.push_back(IncludeCurrent())
    if not graft["degraded"]:
        tf.push_back(RestrictToRepacking())   # 非界面受体保持晶体构象
    PackRotamersMover(sf, tf.create_task_and_apply_taskoperations(pose)).apply(pose)

    mm = MoveMap()
    mm.set_bb(False)          # 主链不动
    mm.set_chi(True)          # 侧链放开
    for i in pep_idx:         # 肽链主链允许极小抖动
        mm.set_bb(i, args.relax_peptide_bb)
    # 主链坐标约束，防止 poly-Gly 骨架在 relax 中塌陷
    cst2 = rosetta.core.scoring.constraints.ConstraintSet()
    for i in list(pep_idx) + list(rec_idx):
        ca = pose.residue(i).xyz("CA")
        cst2.add_constraint(rosetta.core.scoring.constraints.CoordinateConstraint(
            AtomID(pose.residue(i).atom_index("CA"), i),
            pose.residue(i).atom_index("CA"),
            ca, ca,
            func.HarmonicFunc(0.0, args.bb_sd), False))
    pose.add_constraints(cst2)

    fr = FastRelax(sf, args.relax_rounds)
    fr.set_movemap(mm)
    fr.apply(pose)

    # ---- 5) 尝试正式拓扑化二硫键 ------------------------------------------
    topology = "none"
    if ss_report["applied"]:
        r1, r2 = pose.residue(cys_first), pose.residue(cys_last)
        try:
            ok = rosetta.core.conformation.forms_disulfide(r1, r2)
            if ok:
                pose.conformation().change_cys_state(cys_first, "CYD", pose)
                pose.conformation().change_cys_state(cys_last, "CYD", pose)
                topology = "bonded"
            else:
                topology = "coordinate_only"
        except Exception as e:      # noqa: BLE001
            topology = f"coordinate_only({type(e).__name__})"

    # ---- 6) 界面打分 -------------------------------------------------------
    metrics = {}
    try:
        ia = InterfaceAnalyzerMover(f"{pep_chain}_{rec_chain}")
        ia.set_pack_separated(True)
        ia.set_compute_packstat(False)
        ia.apply(pose)
        dh = ia.get_all_data()
        metrics["dG_separated"] = round(dh.dG_separated, 3)
        metrics["dSASA"] = round(dh.dSASA, 1)
        metrics["hbonds_int"] = int(dh.hbonds_int)
        metrics["nres_int"] = int(dh.nres_int)
        metrics["interface_sc"] = round(dh.interface_sc, 3)
    except Exception as e:          # noqa: BLE001
        metrics["interface_error"] = f"{type(e).__name__}: {e}"

    score = sf(pose)
    metrics["total_score"] = round(score, 3)
    metrics["fa_rep"] = round(pose.energies().total_energies()[ScoreType.fa_rep], 3)
    metrics["dslf_fa13"] = round(
        pose.energies().total_energies()[ScoreType.dslf_fa13], 3)

    # 二硫键实测（走 common.dihedral，与脚本 12 同口径）
    r1, r2 = pose.residue(cys_first), pose.residue(cys_last)
    if r1.has("SG") and r2.has("SG"):
        metrics["sg_sg_post"] = round(
            float(np.linalg.norm(_xyz(r1, "SG") - _xyz(r2, "SG"))), 3)
        _dih = dihedral(_xyz(r1, "CB"), _xyz(r1, "SG"),
                        _xyz(r2, "SG"), _xyz(r2, "CB"))
        if _dih == _dih:
            metrics["cb_sg_sg_cb_post"] = round(_dih, 2)
            # 二面角符号约定随实现而异：判据只看幅值，故同时输出绝对值，
            # 避免两份报告看似互相矛盾。
            metrics["cb_sg_sg_cb_post_abs"] = round(abs(_dih), 2)

    metrics.update({
        "disulfide_topology": topology,
        "sg_sg_pre": ss_report["sg_sg_pre"],
        "dih_pre": ss_report["dih_pre"],
        "receptor_atoms_set": n_set,
        "receptor_atoms_missing": n_missing,
        "pose_nres": nres,
        "n_peptide": len(pep_idx),
        "n_receptor": len(rec_idx),
    })
    return pose, metrics


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        description="GGC+N+C 模板环肽全原子侧链重建（Phase 3，PyRosetta 后端）",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)
    ap.add_argument("--root", default=os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))), help="项目根目录")
    ap.add_argument("--mode", choices=["cyclic", "linear"], default="cyclic")
    ap.add_argument("--samples", default="1", help="1..8 或 all 或逗号列表")
    ap.add_argument("--subset", default=None,
                    help="disulfide8 或逗号分隔的 stem 列表")
    ap.add_argument("--out-root", default=None,
                    help="默认 outputs/fullatom_rosetta_{mode}")
    ap.add_argument("--crystal", default=None,
                    help="默认 repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb")
    ap.add_argument("--crystal-chain", default="A")
    ap.add_argument("--peptide-chain", default="A")
    ap.add_argument("--receptor-chain", default="B")
    ap.add_argument("--log-csv", default=None,
                    help="默认 {out_root}/reconstruction_log.csv")
    ap.add_argument("--max-rmsd", type=float, default=1.0,
                    help="受体移植门控阈值 (A)")
    ap.add_argument("--relax-rounds", type=int, default=2)
    ap.add_argument("--relax-peptide-bb", action="store_true", default=False,
                    help="允许肽链主链在 relax 中移动（默认仅侧链）")
    ap.add_argument("--bb-sd", type=float, default=0.5, help="主链坐标约束 sd (A)")
    ap.add_argument("--force-disulfide", action="store_true",
                    help="linear 模式下也加二硫键约束（仅诊断用）")
    ap.add_argument("--dry-run", action="store_true",
                    help="只跑解析/比对/移植几何，不加载 PyRosetta")
    ap.add_argument("--limit", type=int, default=0, help="只处理前 N 个任务（调试）")
    ap.add_argument("--continue-on-error", action="store_true", default=True)
    ap.add_argument("--pyrosetta-opts", default="-mute all -ex1 -ex2 -ex1aro -ex2aro "
                    "-use_input_sc -ignore_zero_occupancy false "
                    "-ignore_unrecognized_res false -ignore_waters true")
    args = ap.parse_args()

    args.root = os.path.abspath(args.root)
    # 输出目录按后端拆分：rosetta 与 openmm 的产物绝不混放，
    # 否则脚本 12 无法判断该行能量来自哪套力场。
    if args.out_root is None:
        args.out_root = os.path.join(args.root, "outputs",
                                     f"fullatom_rosetta_{args.mode}")
    if args.crystal is None:
        args.crystal = os.path.join(
            args.root, "repos", "RFdiffusion", "examples", "input_pdbs",
            "7zkr_GABARAP.pdb")
    if args.log_csv is None:
        args.log_csv = os.path.join(args.out_root, "reconstruction_log.csv")
    os.makedirs(args.out_root, exist_ok=True)
    os.makedirs(os.path.dirname(args.log_csv), exist_ok=True)

    if not os.path.exists(args.crystal):
        raise SystemExit(f"晶体文件不存在: {args.crystal}")
    crystal_chains = parse_pdb_chains(args.crystal)

    jobs = build_jobs(args.root, args.mode, args.subset, args.samples)
    if args.limit:
        jobs = jobs[:args.limit]
    print(f"[plan] backend=rosetta mode={args.mode} jobs={len(jobs)} "
          f"out={args.out_root} dry_run={args.dry_run}", flush=True)
    if not jobs:
        raise SystemExit("没有可执行任务")

    if not args.dry_run:
        import pyrosetta
        pyrosetta.init(extra_options=args.pyrosetta_opts)
        print("[pyrosetta] initialized", flush=True)

    FIELDS = [
        "tag", "stem", "sample", "mode", "status", "scoring_backend",
        "pep_chain", "rec_chain", "n_peptide", "n_receptor",
        "seq_matches_fasta", "receptor_aligned_pairs", "receptor_identity_pct",
        "receptor_rmsd", "graft_mode", "receptor_atoms_set", "receptor_atoms_missing",
        "sg_sg_pre", "dih_pre", "sg_sg_post", "cb_sg_sg_cb_post",
        "cb_sg_sg_cb_post_abs",
        "disulfide_topology", "total_score", "fa_rep", "dslf_fa13",
        "dG_separated", "dSASA", "hbonds_int", "nres_int", "interface_sc",
        "out_pdb", "wall_sec", "error",
    ]
    write_header = not os.path.exists(args.log_csv)
    fh_csv = open(args.log_csv, "a", newline="")
    writer = csv.DictWriter(fh_csv, fieldnames=FIELDS, extrasaction="ignore")
    if write_header:
        writer.writeheader()

    n_ok = n_err = 0
    for k, job in enumerate(jobs, 1):
        t0 = time.time()
        row = {f: "" for f in FIELDS}
        row.update({k2: job[k2] for k2 in ("tag", "stem", "sample")})
        row["mode"] = args.mode
        row["scoring_backend"] = "rosetta"
        try:
            pdb_chains = parse_pdb_chains(job["pdb"])
            pep_chain, rec_chain = pick_chains(
                pdb_chains, args.peptide_chain, args.receptor_chain)
            job["pep_chain"], job["rec_chain"] = pep_chain, rec_chain
            out_pep = pdb_chains[pep_chain]

            problems = validate_peptide(job["seq"], out_pep, job["tag"], job["sample"])
            row["pep_chain"], row["rec_chain"] = pep_chain, rec_chain
            row["n_peptide"] = len(out_pep)
            row["n_receptor"] = len(pdb_chains[rec_chain])
            row["seq_matches_fasta"] = (len(job["seq"]) == len(out_pep))
            if problems:
                raise RuntimeError("; ".join(problems))

            graft = graft_receptor(pdb_chains, crystal_chains, pep_chain, rec_chain,
                                   args.crystal_chain, args.max_rmsd)
            row.update({
                "receptor_aligned_pairs": len(graft["pairs"]),
                "receptor_identity_pct": graft["identity_pct"],
                "receptor_rmsd": graft["receptor_rmsd"],
                "graft_mode": graft["graft_mode"],
            })

            if args.dry_run:
                row["status"] = "dry_run_ok"
                row["receptor_atoms_set"] = sum(len(s) for _, _, s in graft["cells"])
                out_pdb = ""
                n_ok += 1
            else:
                pose, metrics = pyrosetta_layer(job, graft, args, args.crystal)
                out_name = f"fullatom_{job['tag']}_s{job['sample']}.pdb"
                out_pdb = os.path.join(args.out_root, out_name)
                pose.dump_pdb(out_pdb)
                row.update(metrics)
                row["status"] = "ok" if metrics.get("disulfide_topology") != "none" \
                    or args.mode == "linear" else "no_disulfide"
                n_ok += 1

            row["out_pdb"] = out_pdb
        except Exception as e:      # noqa: BLE001
            row["status"] = "error"
            row["error"] = f"{type(e).__name__}: {e}"
            n_err += 1
            if not args.continue_on_error:
                raise
        row["wall_sec"] = round(time.time() - t0, 1)
        writer.writerow(row)
        fh_csv.flush()
        print(f"[{k}/{len(jobs)}] {row['status']:12s} {job['tag']} s{job['sample']} "
              f"{row['wall_sec']}s {row['error'][:60]}", flush=True)

    fh_csv.close()
    print(f"[done] ok={n_ok} err={n_err} log={args.log_csv}", flush=True)
    return 0 if n_err == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
