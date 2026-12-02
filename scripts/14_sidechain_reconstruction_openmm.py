#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""14_sidechain_reconstruction_openmm.py — 全原子侧链重建（OpenMM 后端，无许可）

Phase 3 的免许可回退实现。与脚本 11（PyRosetta 后端）共享
scripts/fullatom_common.py 的输入解析 / 序列比对 / 受体移植 / 几何判据，
两套后端产出的行可直接按 tag+sample 对比，但【能量不可比】（见下）。

为什么不等价于 PyRosetta
  * PyRosetta 做 rotamer 组合优化（PackRotamers + FastRelax），本质是离散
    侧链构象搜索；OpenMM 只做「模板补全 + 连续能量最小化」。所以本脚本给出
    的侧链是【一个合理的、无冲突的单一构象】，不是最优 rotamer。这是能力
    边界，不是实现缺陷。
  * dE_interaction = E_complex − E_peptide − E_receptor，全部在【同一固定
    构象】下取单点能，隐含溶剂用 GB-Neck2。它【不是】结合自由能：
      - 没有构象熵、没有去溶剂化的显式分解、没有热力学积分；
      - 隐含溶剂是多体模型，三项相减里混有溶剂屏蔽变化，不可与 Rosetta
        的 dG_separated 或实验 ΔG 做数值比较。
    因此所有相关列必须与 scoring_backend=openmm / provisional 一起阅读。

管线七步
  1) 组装：受体主链用输出骨架 + 侧链用 7zkr 晶体移植（Kabsch）；
           肽链残基名按 MPNN 设计序列改写（模板 PDB 里全是 GLY！）
  2) PDBFixer：removeHeterogens -> findMissingResidues(置空) ->
               findNonstandardResidues/replace -> findMissingAtoms/addMissingAtoms
               -> addMissingHydrogens(7.0)
  3) createSystem：amber14-all.xml + implicit/gbn2.xml，NoCutoff，
                   constraints=None、rigidWater=False（保证三项能量口径一致）
  4) 加人工约束：SG–SG CustomBondForce(r0=0.203 nm) +
               2× CustomTorsionForce(CB-SG-SG-CB = ±90°) +
               主链重原子 CustomExternalForce 位置约束（防止 poly-Gly 骨架塌陷）
  5) LocalEnergyMinimizer 最小化
  6) 纯力场系统（不含人工约束）下取 E_complex / E_peptide / E_receptor
  7) 几何复测（复用 common.ss_geometry，二面角符号与脚本 12 同口径）

【重要】本机 conda 版 OpenMM 的 CUDA 平台 PTX 与驱动不兼容
（CUDA_ERROR_UNSUPPORTED_PTX_VERSION 222），且默认平台会落到 Reference
（极慢）。脚本默认显式挑选 OpenCL，并把它写进 openmm_platform 列。

用法
  # 纯几何预检（不 import openmm）
  python scripts/14_sidechain_reconstruction_openmm.py --mode cyclic --dry-run --samples 1

  # 单条冒烟
  python scripts/14_sidechain_reconstruction_openmm.py --mode cyclic --samples 1 --limit 1

  # 8/20 子集 / 全量
  python scripts/14_sidechain_reconstruction_openmm.py --mode cyclic --subset disulfide8 --samples all
  python scripts/14_sidechain_reconstruction_openmm.py --mode cyclic --samples all
"""
import argparse
import csv
import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fullatom_common import (  # noqa: E402
    AA1_TO_3,
    BACKBONE_ATOMS,
    SS_DIHEDRAL_IDEAL,
    SS_SG_SG_IDEAL,
    build_jobs,
    graft_receptor,
    parse_pdb_chains,
    pick_chains,
    ss_geometry,
    validate_peptide,
)

KJ_PER_KCAL = 4.184


# =============================================================== 1) 组装输入 PDB
def assemble_input_pdb(pdb_chains, graft, pep_chain, rec_chain, seq, out_path):
    """把「输出骨架 + 晶体移植侧链 + 设计序列残基名」写成 PDBFixer 可读的 PDB。

    为什么必须自己拼：
      * 模板 PDB 的肽链残基名全为 GLY（poly-Gly 骨架），直接交给 PDBFixer
        它会老老实实按 GLY 补全 —— 侧链根本不会出现。
      * 受体链在 RFdiffusion 输出里同样只有 N/CA/C/O，侧链必须来自晶体移植。
    返回统计 dict。
    """
    graft_map = {local_j: (cry_res["resname"], side)
                 for (local_j, cry_res, side) in graft["cells"]}

    lines = []
    serial = 0
    n_pep_atoms = n_rec_atoms = 0

    def emit(chain, resseq, resname, aname, xyz):
        nonlocal serial
        serial += 1
        el = aname[0] if aname[0].isalpha() else aname[1]
        # 规范列位：13-16 原子名，17 altLoc，18-20 残基名，22 链，23-26 残序号
        lines.append("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s"
                     % (serial, aname, resname, chain, resseq,
                        xyz[0], xyz[1], xyz[2], 1.00, 0.00, el))

    for k, r in enumerate(pdb_chains[pep_chain]):
        resname = AA1_TO_3[seq[k]]
        for aname, xyz in r["atoms"].items():
            emit(pep_chain, k + 1, resname, aname, xyz)
            n_pep_atoms += 1

    for j, r in enumerate(pdb_chains[rec_chain]):
        resname, side = graft_map.get(j, (r["resname"], {}))
        for aname, xyz in r["atoms"].items():          # 主链来自输出骨架
            emit(rec_chain, j + 1, resname, aname, xyz)
            n_rec_atoms += 1
        for aname, xyz in side.items():                # 侧链来自晶体移植
            emit(rec_chain, j + 1, resname, aname, xyz)
            n_rec_atoms += 1

    lines += ["TER", "END"]
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    return {"n_atoms_assembled": serial,
            "n_pep_atoms_assembled": n_pep_atoms,
            "n_rec_atoms_assembled": n_rec_atoms,
            "n_grafted_residues": len(graft_map)}


# =============================================================== 2) PDBFixer 补全
def fix_structure(pdb_path, seed=20241127, deterministic=True):
    """模板补全 + 加氢。返回 (fixer, stats)。

    这一步有【两个独立】的随机源，只锁一个没用，两处都必须锁死。

    ── 随机源 1：积分器种子 ───────────────────────────────────────────
    PDBFixer.addMissingAtoms(seed=None) 内部建的是
        LangevinIntegrator(300K, 10/ps, 5fs)          # pdbfixer.py:1281
    不设种子时每次初始化随机流都不同；更糟的是当新加原子间距 < 1.3 A 时
    它还会跑 10×200 步 Langevin 动力学（pdbfixer.py:1308-1310）去"抖开"原子，
    抖动方向完全由随机流决定。→ 传 seed 解决。

    ── 随机源 2：计算平台 ─────────────────────────────────────────────
    PDBFixer 内部是 `mm.Context(system, integrator)`【不指定平台】，
    于是走 OpenMM 的默认平台。本机默认落到 OpenCL（GPU），
    而 GPU 归约/分段求和的浮点顺序不确定 → 同样的种子也得不到同样的坐标。
    另外 _findNearestDistance 的最近原子对比较是"< 1.3 A 就抖动"的
    离散分支，浮点噪声一翻就能让某些 job 走进/走出那个分支，产生跳变。
    实测（cyclic_8 s2）：Reference 平台 + 固定种子 → 3 次重复 spread = 0.000000；
                       默认平台      + 固定种子 → 5.1421 / 5.1767 / 5.1622。
    → 用 --fix-platform（默认 Reference）把平台也固定住。

    ── 为什么这会影响结论 ─────────────────────────────────────────────
    poly-Gly 模板骨架上根本没有 SG，Cys3/CysL 的 Sγ 正好属于"缺失重原子"，
    就是这一步补出来的。起点 Sγ–Sγ 若偶发过远（实测 4.8~9.5 A 都出现过），
    5000 步最小化有时拉不回 2.5 A 以内，最终被判 no_disulfide ——
    表现出来像是"几何不可行"，实际是随机数/平台没锁（见 ISSUES §33）。
    """
    from pdbfixer import PDBFixer

    fx = PDBFixer(filename=pdb_path)
    stats = {"fix_atoms_in": fx.topology.getNumAtoms(),
             "fix_residues_in": fx.topology.getNumResidues(),
             "fix_seed": seed,
             "fix_platform": "Reference" if deterministic else "default"}
    if deterministic:
        # PDBFixer 在 addMissingAtoms 里读 self.platform（pdbfixer.py:1284-1287）
        import openmm as _mm
        fx.platform = _mm.Platform.getPlatformByName("Reference")

    # 与 common.parse_pdb_chains 同语义：真实管线只读 ATOM，配体本就不该进来
    fx.removeHeterogens(keepWater=False)

    fx.findMissingResidues()
    stats["missing_residue_segments"] = len(fx.missingResidues)
    # 不自动补整段缺失残基：多补的残基会凭空插入肽链，破坏 Cys3/CysL 编号对应
    fx.missingResidues = {}

    fx.findNonstandardResidues()
    stats["nonstandard_residues"] = len(fx.nonstandardResidues)
    if fx.nonstandardResidues:
        fx.replaceNonstandardResidues()

    fx.findMissingAtoms()
    stats["residues_with_missing_atoms"] = len(fx.missingAtoms)
    stats["missing_atoms_added"] = sum(len(v) for v in fx.missingAtoms.values())
    stats["missing_terminals_added"] = sum(
        len(v) for v in getattr(fx, "missingTerminals", {}).values())
    # seed 必须显式传：见函数 docstring / ISSUES §33
    fx.addMissingAtoms(seed=seed)
    stats["fix_atoms_heavy"] = fx.topology.getNumAtoms()

    fx.addMissingHydrogens(7.0)
    stats["fix_atoms_total"] = fx.topology.getNumAtoms()
    return fx, stats


# =============================================================== 3) 平台选择
def choose_platform(preferred=None):
    """挑一个【能真正创建 Context】的平台，返回 (Platform, name)。

    注意：getPlatformByName 成功 ≠ 可用。conda 版 OpenMM 的 CUDA 插件会注册
    但 dlopen 失败（PTX 版本不兼容），必须真实建 Context 才算数。
    """
    import openmm

    order = ([preferred] if preferred else []) + ["OpenCL", "CPU", "Reference"]
    seen = set()
    for name in order:
        if not name or name in seen:
            continue
        seen.add(name)
        try:
            pl = openmm.Platform.getPlatformByName(name)
        except Exception:
            continue
        try:
            s = openmm.System()
            s.addParticle(1.0)
            ctx = openmm.Context(s, openmm.VerletIntegrator(0.001), pl)
            del ctx
            return pl, name
        except Exception:
            continue
    raise RuntimeError("没有可用的 OpenMM 平台（CUDA/OpenCL/CPU/Reference 全部加载失败）")


# =============================================================== 4) 力场与约束
def _iter_residues(topology, chain_id):
    for chain in topology.chains():
        if chain.id == chain_id:
            return list(chain.residues())
    return []


# --------------------------------------------------------- CYS -> CYX（二硫键）
def convert_to_cyx(topology, positions, target_res_indices):
    """把指定 Cys 残基改名为 CYX、剔除 SG 上的 HG 氢、并建立 SG–SG 共价键。

    返回 (topology, positions, stats)。

    为什么必须这么做
      amber14 的 CYS 模板在 SG 上挂了一个 HG 氢。PDBFixer 会按模板把它加上
      （实测 Cys3 与 CysL 各有 SG/HG）。一旦把两个 SG 拉到 2.03 Å，两个 HG
      只剩约 1.4 Å，LJ 短程排斥量级 10^3~10^4 kJ/mol，远大于二硫键约束，
      最小化必然把 SG 推开 —— 二硫键永远建不起来。CYX 模板没有 HG，这是
      处理二硫键的标准做法。

    实现要点
      * Residue.name 在 OpenMM 8.6 里是【可写】属性，原地改名即可；
        不要手写重建 Topology —— 那样会丢掉所有 Bond/Settle 信息并触发
        "No template found for residue 0 (GLY)"。
      * 删 HG 走 Modeller.delete，且【必须传 Atom 对象而非 atom.index】。
        Modeller.delete 内部用 `atom in deleteSet` 做对象身份比较，传整数
        索引会一个都删不掉，而且不报错 —— 表现为"HG 明明还在，却报告
        n_hg_removed=2"。这个坑同样存在于 subset_energy 的链裁剪。
      * 【必须在拓扑里加真正的 SG–SG 共价键】。amber14 只有 CCYX 模板
        （两个 Cys 连成胱氨酸的那一种），没有"孤立 CYX"。若只改名 + 删 HG
        而不加键，createSystem 会抛
        "No template found for residue 18 (CYX). The atoms and bonds in the
         residue match CCYX, but the set of externally bonded atoms is missing
         1 S atom."
        加键之后每个 CYX 的 SG 都有 1 个外部 S 邻居，正好匹配 CCYX 模板。
      * 加键时旧拓扑里的 Atom 对象在 Modeller 里已被替换，必须用
        `mod.topology` 上的新对象（通过 residue 序号 + 原子名重新取）。
    """
    from openmm.app import Modeller

    target = set(target_res_indices)
    labels, drop = [], []
    for chain in topology.chains():
        for res in chain.residues():
            if res.index not in target:
                continue
            if not any(a.name == "SG" for a in res.atoms()):
                continue
            res.name = "CYX"
            labels.append(f"{chain.id}:{res.id}")
            for a in res.atoms():
                if a.name == "HG":
                    drop.append(a)          # Atom 对象，不能是 a.index

    stats = {"cyx_residues": labels,
             "cyx_applied": bool(labels),
             "n_hg_removed": 0,
             "ss_covalent_bond": False}

    if not labels:
        return topology, positions, stats

    if drop:
        mod = Modeller(topology, positions)
        mod.delete(drop)
        stats["n_hg_removed"] = topology.getNumAtoms() - mod.topology.getNumAtoms()
        topology, positions = mod.topology, mod.positions

    # ---- 在（可能已重建的）拓扑上加 SG–SG 共价键 ---------------------------
    if len(target) == 2:
        idx = sorted(target)
        sgs = {}
        for chain in topology.chains():
            for res in chain.residues():
                if res.index in idx:
                    for a in res.atoms():
                        if a.name == "SG":
                            sgs[res.index] = a
        if len(sgs) == 2:
            a1, a2 = sgs[idx[0]], sgs[idx[1]]
            topology.addBond(a1, a2)
            stats["ss_covalent_bond"] = True

    return topology, positions, stats


def _cyx_labels(topology, target):
    out = []
    for chain in topology.chains():
        for res in chain.residues():
            if res.index in target:
                out.append((chain.id, res.id))
    return out


def _find_ss_atoms(topology, chain_id, i_first, i_last):
    """按链内序号取 (SG/SG/CB/CB) 四个原子。缺任何一个则返回 None。"""
    res = _iter_residues(topology, chain_id)
    if len(res) <= max(i_first, i_last):
        return None
    r1, r2 = res[i_first], res[i_last]

    def pick(r, name):
        return next((a for a in r.atoms() if a.name == name), None)

    sg1, sg2 = pick(r1, "SG"), pick(r2, "SG")
    if sg1 is None or sg2 is None:
        return None
    return {"r1": r1, "r2": r2, "sg1": sg1, "sg2": sg2,
            "cb1": pick(r1, "CB"), "cb2": pick(r2, "CB")}


def _cyx_sg_pairs(topology):
    """找出拓扑里所有 CYX 残基的 SG 原子；恰好两个时返回原子对，否则 None。"""
    sgs = [a for ch in topology.chains() for r in ch.residues()
           if r.name == "CYX" for a in r.atoms() if a.name == "SG"]
    return (sgs[0], sgs[1]) if len(sgs) == 2 else None


def _exclude_ss_nonbonded(system, i, j):
    """清空 SG–SG 这一对的 LJ + 库仑交互。

    CYX 模板已去掉 SG 上的 HG，但两个残基在拓扑里仍是两个独立 molecule，
    NonbondedForce 照样给 SG–SG 一对 LJ（σ≈3.56 Å、ε≈1.05 kJ/mol）与
    -0.2×-0.2 的库仑项。r=2.03 Å 远小于 2^(1/6)σ≈4.0 Å，排斥会与二硫键
    约束直接对抗。用 addException(0, 1, 0) 把这一对置零，只保留谐波约束。

    注意：GB 隐式溶剂（CustomGBForce）不在此列，它对 SG–SG 仍有少量
    溶剂化贡献；量级温和，且三项能量（complex/peptide/receptor）用同一
    口径，相减时基本抵消。已在 docs/ISSUES.md 记录。
    """
    import openmm

    for k in range(system.getNumForces()):
        f = system.getForce(k)
        if not isinstance(f, openmm.NonbondedForce):
            continue
        # 拓扑里已有 SG–SG 共价键时，amber14 会把它当 1-2 相互作用自动加
        # exception（chargeProd=0, sigma=1, epsilon=0）。此时再 addException
        # 会抛 "NonbondedForce: There is already an exception for particle ...",
        # 所以必须先扫一遍已有 exception。
        for e in range(f.getNumExceptions()):
            p1, p2, _cp, _sig, _eps = f.getExceptionParameters(e)
            if {p1, p2} == {i, j}:
                return False       # 已被 1-2 排除，无需重复置零
        f.addException(i, j, 0.0, 1.0, 0.0)
        return True
    return False


def _create_pure_system(topology, exclude_ss=True):
    """纯力场系统（不含人工约束），三项能量分解共用同一口径。"""
    from openmm.app import ForceField, NoCutoff

    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")
    s = ff.createSystem(topology, nonbondedMethod=NoCutoff,
                        constraints=None, rigidWater=False)
    if exclude_ss:
        pair = _cyx_sg_pairs(topology)
        if pair is not None:
            _exclude_ss_nonbonded(s, pair[0].index, pair[1].index)
    return s


def build_system(topology, ss_pair=None, bb_k=0.0, ss_k=0.0, torsion_k=0.0):
    """建系统。ss_pair=(res_idx_first, res_idx_last, chain_id)（0-based 链内序号）。

    返回 (system, info)
    """
    import openmm

    system = _create_pure_system(topology, exclude_ss=True)

    info = {"ss_applied": False}

    # ---- 4a) SG–SG 谐波约束 -------------------------------------------------
    if ss_pair is not None:
        at = _find_ss_atoms(topology, ss_pair[2], ss_pair[0], ss_pair[1])
        if at is not None and ss_k > 0:
            sg1, sg2 = at["sg1"], at["sg2"]
            ss = openmm.CustomBondForce("0.5*k_ss*(r-r0_ss)^2")
            ss.addGlobalParameter("k_ss", ss_k)
            ss.addGlobalParameter("r0_ss", SS_SG_SG_IDEAL / 10.0)   # nm
            ss.addBond(sg1.index, sg2.index, [])
            ss.setName("SS_SG_SG")
            system.addForce(ss)
            info["ss_applied"] = True
            info["ss_bond_atoms"] = (sg1.index, sg2.index)

            # ---- 4b) CB–SG–SG–CB 二面角（±90° 两个等价极小）-----------------
            cb1, cb2 = at["cb1"], at["cb2"]
            if cb1 is not None and cb2 is not None and torsion_k > 0:
                # 单条 180° 周期势：U = 0.5*k*(1 - cos(2*(theta - theta0)))
                # 极小出现在 theta0 与 theta0+180°，因此取 theta0=+90° 就同时
                # 得到 +90° 和 -90° 两个等价极小 —— 这正是二硫键的手性自由度，
                # 不必也不应把结构锁死在某一手性上。
                #
                # 【不要】建两条 Force 分别约束 +90 和 -90：两者会用同名全局参数
                # theta0_tor 而默认值不同，OpenMM 会直接抛
                # "Two Forces define different default values for the parameter
                #  'theta0_tor'" 并拒绝创建 Context。
                tor = openmm.CustomTorsionForce(
                    "0.5*k_tor*(1-cos(2*(theta-theta0_tor)))")
                tor.addGlobalParameter("k_tor", torsion_k)
                tor.addGlobalParameter("theta0_tor",
                                       np.deg2rad(SS_DIHEDRAL_IDEAL))
                tor.addTorsion(cb1.index, sg1.index, sg2.index, cb2.index, [])
                tor.setName("SS_TORSION")
                system.addForce(tor)
                info["ss_torsion_applied"] = True
        else:
            info["ss_reason"] = "SG/CB 缺失，无法加二硫键约束"

    # ---- 4c) 主链重原子位置约束（防 poly-Gly 骨架塌陷）-----------------------
    if bb_k > 0:
        pos = []
        for chain in topology.chains():
            for res in chain.residues():
                for a in res.atoms():
                    if a.name in BACKBONE_ATOMS:
                        p = topology_positions_atom(topology, a)
                        pos.append((a.index, p))
        if pos:
            ext = openmm.CustomExternalForce(
                "0.5*k_bb*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            ext.addGlobalParameter("k_bb", bb_k)
            ext.addPerParticleParameter("x0")
            ext.addPerParticleParameter("y0")
            ext.addPerParticleParameter("z0")
            for idx, p in pos:
                ext.addParticle(idx, [p[0], p[1], p[2]])
            ext.setName("BB_POSRESTRAINT")
            system.addForce(ext)
            info["bb_restrained_atoms"] = len(pos)

    return system, info


# 建约束时需要「当前坐标」，用模块级临时变量避开把 positions 传进一堆函数
_POSITIONS = None


def _pos_xyz(positions, idx):
    """取第 idx 个原子的 (x, y, z)（nm）。

    必须同时兼容三种形态：
      * openmm 的 Vec3 对象（`.x/.y/.z`）—— PDBFixer/Modeller 的 positions
      * `getPositions(asNumpy=True)` 返回的纯 numpy 数组 (N,3)
      * `getPositions(asNumpy=True)`【未去单位】时返回的 Quantity (N,3)，
        此时 `p[0]` 仍是 Quantity，直接 float() 会抛
        "TypeError: Quantity.__float__ returned non-float (type Quantity)"
    这里统一走 `value_in_unit(nanometer)`，对 numpy 数组是 no-op 语义。
    """
    import openmm

    p = positions[idx]
    if hasattr(p, "x"):
        return (p.x, p.y, p.z)
    if hasattr(p, "value_in_unit"):
        p = p.value_in_unit(openmm.unit.nanometer)
    return (float(p[0]), float(p[1]), float(p[2]))


def topology_positions_atom(topology, atom):
    """取该原子在当前坐标数组里的 xyz（nm）。"""
    return _pos_xyz(_POSITIONS, atom.index)


# =============================================================== 5) 单点能量
def single_point_energy(context, platform):
    """最小化后取势能（kJ/mol）。"""
    import openmm
    st = context.getState(getEnergy=True)
    return st.getPotentialEnergy().value_in_unit(openmm.unit.kilojoule_per_mole)


def subset_energy(topology, positions, keep_chain_ids, platform):
    """只保留指定链，重建纯力场系统并取单点能（kJ/mol）。

    用 Modeller.delete 做拓扑裁剪：肽链与受体之间没有共价键，直接删另一条链
    不会破坏任何键，因此这是干净的片段化。

    【坑】Modeller.delete 接受的是 Chain/Residue/Atom【对象】列表，
    传整数原子索引会被静默忽略（内部按 `atom in deleteSet` 做对象身份比较），
    结果一条链都没删，peptide/receptor 两项能量退化成同一个复合物能量。
    """
    from openmm.app import ForceField, Modeller, NoCutoff
    import openmm

    drop = [chain for chain in topology.chains()
            if chain.id not in keep_chain_ids]
    mod = Modeller(topology, positions)
    if drop:
        mod.delete(drop)
    n_atoms = mod.topology.getNumAtoms()
    if n_atoms == 0:
        return None, 0
    ff = ForceField("amber14-all.xml", "implicit/gbn2.xml")
    s = ff.createSystem(mod.topology, nonbondedMethod=NoCutoff,
                        constraints=None, rigidWater=False)
    ctx = openmm.Context(s, openmm.VerletIntegrator(0.001), platform)
    ctx.setPositions(mod.positions)
    e = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        openmm.unit.kilojoule_per_mole)
    del ctx
    return e, n_atoms


# =============================================================== 6) 主流程
def reconstruct(job, args, crystal_chains, platform, platform_name):
    """单个 (tag, sample) 的全流程。返回 metrics dict。"""
    import openmm
    from openmm.app import PDBFile

    global _POSITIONS

    metrics = {}
    pdb_chains = parse_pdb_chains(job["pdb"])
    pep_chain, rec_chain = pick_chains(
        pdb_chains, args.peptide_chain, args.receptor_chain)
    job["pep_chain"], job["rec_chain"] = pep_chain, rec_chain
    out_pep = pdb_chains[pep_chain]

    metrics["n_peptide"] = len(out_pep)
    metrics["n_receptor"] = len(pdb_chains[rec_chain])
    metrics["seq_matches_fasta"] = (len(job["seq"]) == len(out_pep))

    problems = validate_peptide(job["seq"], out_pep, job["tag"], job["sample"])
    if problems:
        raise RuntimeError("; ".join(problems))

    graft = graft_receptor(pdb_chains, crystal_chains, pep_chain, rec_chain,
                           args.crystal_chain, args.max_rmsd)
    metrics.update({
        "receptor_aligned_pairs": len(graft["pairs"]),
        "receptor_identity_pct": graft["identity_pct"],
        "receptor_rmsd": graft["receptor_rmsd"],
        "graft_mode": graft["graft_mode"],
    })

    os.makedirs(args.out_root, exist_ok=True)
    tmp_pdb = os.path.join(args.out_root, f".input_{job['tag']}_s{job['sample']}.pdb")
    asm = assemble_input_pdb(pdb_chains, graft, pep_chain, rec_chain,
                             job["seq"], tmp_pdb)
    metrics.update(asm)
    metrics["receptor_atoms_set"] = sum(len(s) for _, _, s in graft["cells"])

    try:
        fx, fix_stats = fix_structure(
            tmp_pdb, seed=args.fix_seed,
            deterministic=(args.fix_platform == "Reference"))
    finally:
        if not args.keep_input_pdb and os.path.exists(tmp_pdb):
            os.unlink(tmp_pdb)
    metrics.update(fix_stats)
    metrics["openmm_platform"] = platform_name

    # ---- 定位 Cys3 与 CysL 的链内序号 ---------------------------------------
    topology = fx.topology
    positions = fx.positions
    pep_res = _iter_residues(topology, pep_chain)
    n_pep = len(pep_res)
    ss_pair = None
    if args.mode == "cyclic" and n_pep >= 4:
        ss_pair = (2, n_pep - 1, pep_chain)      # 0-based: 第 3 位 与 末位

    # ---- CYS -> CYX --------------------------------------------------------
    # PDBFixer 按 amber14 的 CYS 模板在 SG 上挂了 HG。若把两个 SG 拉到 2.03 Å，
    # 两个 HG 仅剩 ~1.4 Å，LJ 排斥可达 10^3~10^4 kJ/mol，二硫键约束会被压过。
    # 改 CYX 并删 HG 后，SG–SG 只受谐波约束；再把这一对的 LJ/库仑置零。
    # linear 对照线不加二硫键，故不做 CYX 转换（保持与实验基线的可比性）。
    if ss_pair is not None:
        cyx_indices = []
        for c in topology.chains():
            if c.id != pep_chain:
                continue
            chain_res = list(c.residues())
            cyx_indices = [chain_res[ss_pair[0]].index,
                           chain_res[ss_pair[1]].index]
            break
        topology, positions, cyx_stats = convert_to_cyx(
            topology, positions, cyx_indices)
        metrics.update(cyx_stats)
    else:
        metrics["cyx_applied"] = False
        metrics["cyx_residues"] = []
        metrics["n_hg_removed"] = 0

    # ---- 先量一次几何（补全后、最小化前）-----------------------------------
    pre = _geom_from_topology(topology, positions, pep_chain)
    metrics["sg_sg_pre"] = pre["sg_sg"]
    metrics["dih_pre"] = pre["dih"]

    # ---- 建系统 + 最小化 ---------------------------------------------------
    _POSITIONS = positions
    try:
        system, sysinfo = build_system(
            topology, ss_pair=ss_pair, bb_k=args.bb_k, ss_k=args.ss_k,
            torsion_k=args.torsion_k)
    finally:
        _POSITIONS = None
    metrics.update({k: v for k, v in sysinfo.items() if k != "ss_bond_atoms"})
    metrics["n_atoms_system"] = system.getNumParticles()
    metrics["n_forces_system"] = system.getNumForces()

    integrator = openmm.VerletIntegrator(0.001)
    ctx = openmm.Context(system, integrator, platform)
    ctx.setPositions(positions)
    if args.min_iters > 0:
        openmm.LocalEnergyMinimizer.minimize(ctx, args.tol, args.min_iters)
    st = ctx.getState(getPositions=True)
    # asNumpy=True 仍是带单位的 Quantity (N,3)×nm；显式去单位，下游一律按
    # 裸 numpy（单位 nm）处理，避免 float(Quantity) 报
    # "TypeError: Quantity.__float__ returned non-float (type Quantity)"。
    new_pos = st.getPositions(asNumpy=True).value_in_unit(openmm.unit.nanometer)
    metrics["min_iters_cap"] = args.min_iters

    # ---- 纯力场下的片段能量分解 -------------------------------------------
    if not args.no_energy:
        pure = _create_pure_system(topology, exclude_ss=True)
        ctx2 = openmm.Context(pure, openmm.VerletIntegrator(0.001), platform)
        ctx2.setPositions(new_pos)
        e_complex = ctx2.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            openmm.unit.kilojoule_per_mole)
        e_pep, n_pep_atoms = subset_energy(topology, new_pos, {pep_chain}, platform)
        e_rec, n_rec_atoms = subset_energy(topology, new_pos, {rec_chain}, platform)
        del ctx2
        metrics.update({
            "e_complex_kj": round(e_complex, 1),
            "e_peptide_kj": round(e_pep, 1) if e_pep is not None else "",
            "e_receptor_kj": round(e_rec, 1) if e_rec is not None else "",
            "n_atoms_peptide": n_pep_atoms,
            "n_atoms_receptor": n_rec_atoms,
        })
        if e_pep is not None and e_rec is not None:
            de = e_complex - e_pep - e_rec
            metrics["dE_interaction_kj"] = round(de, 1)
            metrics["dE_interaction_kcal"] = round(de / KJ_PER_KCAL, 2)

    # ---- 几何复测 ----------------------------------------------------------
    post = _geom_from_topology(topology, new_pos, pep_chain)
    metrics["sg_sg_post"] = post["sg_sg"]
    metrics["cb_sg_sg_cb_post"] = post["dih"]
    metrics["cb_sg_sg_cb_post_abs"] = post["dih_abs"]
    metrics["disulfide_bonded"] = post["bonded"]
    metrics["disulfide_plausible"] = post["plausible"]
    if post["reason"]:
        metrics["geom_reason"] = post["reason"]

    if args.mode == "linear" and ss_pair is None:
        metrics["disulfide_topology"] = "none"
    elif sysinfo.get("ss_applied"):
        metrics["disulfide_topology"] = "geometric_restraint"
    else:
        metrics["disulfide_topology"] = "none"

    # ---- 落盘 --------------------------------------------------------------
    out_name = f"fullatom_openmm_{job['tag']}_s{job['sample']}.pdb"
    out_pdb = os.path.join(args.out_root, out_name)
    with open(out_pdb, "w") as fh:
        # 【必须补回 nm 单位】new_pos 已被去单位成裸 numpy（单位 nm）。
        # PDBFile.writeFile 只有在 positions 带 unit 时才做 nm -> A 的 ×10 换算；
        # 传裸数组会原样打印 nm 数值，产出的 PDB 里 N-CA 距离是 0.146 而不是
        # 1.46，所有下游几何判据（SG-SG、界面接触）全部失真 —— 而且不报错。
        # 实测症状：脚本 12 报 min_iface_dist=0.177、iface_contacts=479326。
        PDBFile.writeFile(topology, new_pos * openmm.unit.nanometer, fh)
    metrics["out_pdb"] = out_pdb
    # PDB 里 CYX 会被 OpenMM 写成 HETATM（CYX 不在 OpenMM 的标准残基表里）。
    # 脚本 12 只读 ATOM 行，因此必须让它接受"氨基酸类 HETATM"，见脚本 12。

    del ctx, integrator
    return metrics


def _geom_from_topology(topology, positions, chain_id):
    """从 OpenMM 拓扑与坐标取 Cys3/CysL 的 Sg-Sg 与二面角（nm -> A）。"""
    res = _iter_residues(topology, chain_id)
    if len(res) < 4:
        return {"sg_sg": None, "dih": None, "dih_abs": None,
                "bonded": False, "plausible": False, "reason": "peptide too short"}
    r1, r2 = res[2], res[-1]

    def pick(r, name):
        for a in r.atoms():
            if a.name == name:
                return np.array(_pos_xyz(positions, a.index)) * 10.0   # nm -> A
        return None

    g1 = {"atoms": {}}
    g2 = {"atoms": {}}
    for name in ("SG", "CB"):
        c1, c2 = pick(r1, name), pick(r2, name)
        if c1 is not None:
            g1["atoms"][name] = c1
        if c2 is not None:
            g2["atoms"][name] = c2
    return ss_geometry(g1, g2)


# =============================================================== 7) main
FIELDS = [
    "tag", "stem", "sample", "mode", "status", "scoring_backend",
    "pep_chain", "rec_chain", "n_peptide", "n_receptor", "seq_matches_fasta",
    "receptor_aligned_pairs", "receptor_identity_pct", "receptor_rmsd",
    "graft_mode", "receptor_atoms_set",
    "n_atoms_assembled", "n_pep_atoms_assembled", "n_rec_atoms_assembled",
    "n_grafted_residues",
    "missing_residue_segments", "nonstandard_residues",
    "residues_with_missing_atoms", "missing_atoms_added", "missing_terminals_added",
    "fix_atoms_in", "fix_atoms_heavy", "fix_atoms_total", "fix_seed", "fix_platform",
    "n_atoms_system", "n_forces_system", "ss_applied", "ss_torsion_applied",
    "cyx_applied", "n_hg_removed", "ss_covalent_bond",
    "bb_restrained_atoms", "min_iters_cap",
    "sg_sg_pre", "dih_pre", "sg_sg_post", "cb_sg_sg_cb_post",
    "cb_sg_sg_cb_post_abs", "disulfide_bonded", "disulfide_plausible",
    "geom_reason", "disulfide_topology",
    "e_complex_kj", "e_peptide_kj", "e_receptor_kj",
    "dE_interaction_kj", "dE_interaction_kcal",
    "n_atoms_peptide", "n_atoms_receptor",
    "openmm_platform", "out_pdb", "wall_sec", "error",
]


def main():
    ap = argparse.ArgumentParser(
        description="GGC+N+C 模板环肽全原子侧链重建（Phase 3，OpenMM 后端，无许可）",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)
    ap.add_argument("--root", default=os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))))
    ap.add_argument("--mode", choices=["cyclic", "linear"], default="cyclic")
    ap.add_argument("--samples", default="1", help="1..8 或 all 或逗号列表")
    ap.add_argument("--subset", default=None, help="disulfide8 或逗号分隔 stem 列表")
    ap.add_argument("--out-root", default=None,
                    help="默认 outputs/fullatom_openmm_{mode}")
    ap.add_argument("--crystal", default=None,
                    help="默认 repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb")
    ap.add_argument("--crystal-chain", default="A")
    ap.add_argument("--peptide-chain", default="A")
    ap.add_argument("--receptor-chain", default="B")
    ap.add_argument("--log-csv", default=None,
                    help="默认 {out_root}/reconstruction_log.csv")
    ap.add_argument("--max-rmsd", type=float, default=1.0)
    ap.add_argument("--platform", default=None,
                    help="强制平台名（CUDA/OpenCL/CPU/Reference），默认自动挑 OpenCL")
    # 约束强度（OpenMM 单位：kJ/mol/nm^2 与 kJ/mol）
    ap.add_argument("--ss-k", type=float, default=1.0e5,
                    help="SG-SG 谐波力常数 (kJ/mol/nm^2)，0 表示不加")
    # 默认值必须是 5000，不能是 100。
    # 二面角项是单条 180° 周期势 U=0.5*k*(1-cos(2*(θ-90°)))，量纲 kJ/mol；
    # 而 SG–SG 谐波与主链位置约束都是 1e5 kJ/mol/nm^2 量级。k_tor=100 时
    # 二面角项在总能量里被彻底淹没，实测 160 条全量中有 15 条（9.4%）停在
    # 17–59°，判为 disulfide_bonded=False —— 不是几何不可行，是力常数太弱拉不动。
    # 参数扫描（stem 2/3/11 × 3 samples，见 ISSUES §33）：
    #   k=100   → 5/9 合格（17–98°）   ← 旧默认值
    #   k=1000  → 9/9 合格（86–99°）
    #   k=5000  → 9/9 合格（89–92°，收敛到理想 ±90）  ← 新默认值
    #   k=20000 → 9/9 合格（89.7–90.5°，过刚，几何有畸变风险）
    ap.add_argument("--torsion-k", type=float, default=5000.0,
                    help="CB-SG-SG-CB 二面角力常数 (kJ/mol)，0 表示不加；"
                         "默认 5000，过低（如 100）会被 SG-SG 与主链约束淹没，"
                         "导致二面角停在 60° 以下")
    ap.add_argument("--bb-k", type=float, default=1.0e5,
                    help="主链重原子位置约束 (kJ/mol/nm^2)，0 表示不加")
    ap.add_argument("--fix-seed", type=int, default=20241127,
                    help="PDBFixer.addMissingAtoms 的随机种子。必须固定，"
                         "否则补建的 Sγ 起点每次不同（见 ISSUES §33）")
    ap.add_argument("--fix-platform", choices=["Reference", "default"],
                    default="Reference",
                    help="PDBFixer 内部松弛用的平台。默认 Reference（确定性）；"
                         "default 表示交给 OpenMM 自己挑（会落到 OpenCL/GPU，"
                         "浮点顺序不定，同种子也不同结果）")
    ap.add_argument("--min-iters", type=int, default=5000,
                    help="LocalEnergyMinimizer 最大迭代；0 表示只做单点能")
    ap.add_argument("--tol", type=float, default=10.0, help="最小化收敛容差 kJ/mol/nm")
    ap.add_argument("--no-energy", action="store_true",
                    help="跳过 E_complex/E_peptide/E_receptor 三项分解（更快）")
    ap.add_argument("--keep-input-pdb", action="store_true",
                    help="保留中间组装 PDB（排错用）")
    ap.add_argument("--dry-run", action="store_true",
                    help="只跑解析/比对/移植/组装几何，不 import openmm")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--shard-index", type=int, default=0,
                    help="分片序号（0 起），配合 --shard-count 使用")
    ap.add_argument("--shard-count", type=int, default=1,
                    help="总分片数；>1 时只跑 jobs[shard_index::shard_count]")
    ap.add_argument("--continue-on-error", action="store_true", default=True)
    args = ap.parse_args()

    args.root = os.path.abspath(args.root)
    if args.out_root is None:
        args.out_root = os.path.join(args.root, "outputs",
                                     f"fullatom_openmm_{args.mode}")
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
    # 进程级分片：同一进程内反复创建 OpenCL Context 会在第 ~49 个 job 处
    # 触发 clCreateContext(-6)（CL_OUT_OF_HOST_MEMORY，属驱动侧泄漏，见 ISSUES §32）。
    # 因此长批次必须切成多个短进程；分片必须在 --limit 之后做，保证语义是"这批里取第 i 片"。
    if args.shard_count < 1:
        raise SystemExit("--shard-count 必须 >= 1")
    if not (0 <= args.shard_index < args.shard_count):
        raise SystemExit(f"--shard-index 必须在 [0, {args.shard_count}) 内")
    n_total = len(jobs)
    if args.shard_count > 1:
        jobs = jobs[args.shard_index::args.shard_count]
    if not jobs:
        raise SystemExit("没有可执行任务")

    platform = platform_name = None
    if not args.dry_run:
        platform, platform_name = choose_platform(args.platform)
        print(f"[openmm] platform={platform_name} "
              f"version={__import__('openmm').version.version}", flush=True)

    print(f"[plan] backend=openmm mode={args.mode} jobs={len(jobs)}/{n_total} "
          f"shard={args.shard_index}/{args.shard_count} "
          f"out={args.out_root} dry_run={args.dry_run}", flush=True)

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
        row["scoring_backend"] = "openmm"
        try:
            if args.dry_run:
                pdb_chains = parse_pdb_chains(job["pdb"])
                pep_chain, rec_chain = pick_chains(
                    pdb_chains, args.peptide_chain, args.receptor_chain)
                if len(job["seq"]) != len(pdb_chains[pep_chain]):
                    raise RuntimeError(
                        f"len(fasta)={len(job['seq'])} != "
                        f"len(pdb_pep)={len(pdb_chains[pep_chain])}")
                graft = graft_receptor(pdb_chains, crystal_chains, pep_chain,
                                       rec_chain, args.crystal_chain, args.max_rmsd)
                row.update({
                    "pep_chain": pep_chain, "rec_chain": rec_chain,
                    "n_peptide": len(pdb_chains[pep_chain]),
                    "n_receptor": len(pdb_chains[rec_chain]),
                    "seq_matches_fasta": True,
                    "receptor_aligned_pairs": len(graft["pairs"]),
                    "receptor_identity_pct": graft["identity_pct"],
                    "receptor_rmsd": graft["receptor_rmsd"],
                    "graft_mode": graft["graft_mode"],
                    "receptor_atoms_set": sum(len(s) for _, _, s in graft["cells"]),
                    "n_grafted_residues": graft["n_sidechain_cells"],
                    "status": "dry_run_ok",
                })
                n_ok += 1
            else:
                metrics = reconstruct(job, args, crystal_chains,
                                      platform, platform_name)
                row.update({k2: job[k2] for k2 in ("pep_chain", "rec_chain")})
                row.update(metrics)
                if args.mode == "linear":
                    row["status"] = "ok"
                elif metrics.get("disulfide_bonded"):
                    row["status"] = "ok"
                else:
                    row["status"] = "no_disulfide"
                n_ok += 1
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
              f"{row['wall_sec']}s  sg={row['sg_sg_post']} "
              f"dE={row['dE_interaction_kcal']} {row['error'][:70]}", flush=True)

    fh_csv.close()
    print(f"[done] ok={n_ok} err={n_err} log={args.log_csv}", flush=True)
    return 0 if n_err == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
