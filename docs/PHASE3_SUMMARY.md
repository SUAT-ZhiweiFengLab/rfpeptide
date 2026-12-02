# Phase 3 成果报告：OpenMM 全原子侧链重建与二硫键/界面筛查

| 项目 | 内容 |
|---|---|
| 生成日期 | 2026-12-02 |
| 数据快照 | `outputs/verification_fullatom_openmm_cyclic.csv`（61 列 / 160 行）、`outputs/fullatom_openmm_cyclic/reconstruction_log.csv`（59 列 / 160 行）、`outputs/verification_fullatom_openmm_linear.csv`（61 列 / 160 行） |
| 配套明细表 | `outputs/phase3_candidates_typical.csv`（24 列 / 160 行） |
| 缺陷与根因档案 | `docs/ISSUES.md` §33（§19/§20/§22/§23/§26/§27/§28/§30/§31/§32 为相关条目） |
| 适用范围 | cyclic 160 条与 linear 160 条均为**新口径**（同批参数、59 列同构、`fix_seed`/`fix_platform` 齐备）；linear 旧口径产物仅作历史保留 |

---

## 1. 一句话结论

本流程**可以**当作「二硫键可行性 + 界面能量」的**筛查工具**：160 条环肽中 159 条成功建立 Sγ–Sγ 共价键（0.9938），静默失败 0 条，起点几何在固定种子与固定平台下逐位可复现；
但它**不能**当作绝对结合自由能预测工具——`dE_interaction` 是**固定构象下的力场单点能量差**，不含熵、不含溶剂、不做构象采样，与 Rosetta 的 `dG_separated` 不可比（§28、§30）。

---

## 2. 范围与产物清单

### 2.1 输入

| 输入 | 规模 / 说明 |
|---|---|
| Phase 2 骨架 | 20 个 stem × 8 个 sample = 160 条环肽（`outputs/templated_cyclic/`） |
| 受体 | `7zkr_GABARAP` 链 A，115 个残基，1949 个重原子 |
| 设计序列 | `outputs/mpnn_fixed/{mode}_{stem}/seqs/{mode}_{stem}.fa`，每个 FASTA 含 8 条 `T=` 设计记录 + 1 条 native 记录（native **不计入** sample 编号） |
| 作业总数 | 40 tag × 8 sample = 320 个 job（cyclic 160 + linear 160） |

### 2.2 产物

| 产物 | 说明 |
|---|---|
| `scripts/14_sidechain_reconstruction_openmm.py` | 全原子重建主脚本（PDBFixer 补原子 → CYX → 约束最小化 → 能量分解） |
| `scripts/fullatom_common.py` | 公共工具（挑链、序列校验、graft、组装、几何量计算） |
| `scripts/12_verify_fullatom_outputs.py` | 独立校验脚本（**不复用**重建脚本的中间量，全部从 PDB 重算） |
| `scripts/13_run_fullatom_pipeline.sh` | 流水线驱动（g3 / subset / full / verify / all，支持 `--shards`） |
| `outputs/fullatom_openmm_cyclic/` | cyclic 160 条产物（PDB + `reconstruction_log.csv`） |
| `outputs/fullatom_openmm_linear/` | linear 160 条产物（新口径，本轮重跑） |
| `outputs/verification_fullatom_openmm_{cyclic,linear}.{csv,json,md}` | 独立校验结果三件套 |
| `outputs/phase3_candidates_typical.csv` | 本报告配套的 160 行候选明细表 |

> **口径说明**：linear 已按新口径重跑，与 cyclic 列结构完全同构（59 列，双向差集为空）。但 linear 天然不建二硫键（`n_forces_system=7`，无 SG–SG 谐波与二面角项），因此 `dE_interaction` 仍**不得**与 cyclic 直接横向比较（两者可用的 force 项不同：9 个 vs 7 个，§30）。

---

## 3. 算法流程

```
Phase 2 骨架 PDB（poly-Gly，肽链 + 受体）
   │
   ├─ pick_chains()            按链长/序列特征识别肽链与受体链
   ├─ validate_peptide()       长度 16–25、Cys 位置、序列与 FASTA 一致性
   │
   ├─ graft_receptor()         nw_align 做序列比对 → 在 CA 上做 Kabsch 叠加
   │                           实测：115 对 CA，RMSD 0.315–0.319 Å，identity 100%
   │
   ├─ assemble_input_pdb()     肽链 + 受体合成单一复合物 PDB
   │
   ├─ PDBFixer.fix_structure() addMissingAtoms（补 CB/SG 等缺失重原子）
   │                           ├─ fx.platform = Reference   ← 随机源 1（锁浮点归约顺序）
   │                           └─ addMissingAtoms(seed=...) ← 随机源 2（锁随机流）
   │                           fx.missingResidues = {}       ← 不补缺失残基段
   │
   ├─ CYS → CYX 重命名 + 删除 HG
   │                           并在 Topology 上 **真实 addBond(SG, SG)**
   │                           （amber14 只有 CCYX 模板，只改名+删 H 会报
   │                            "No template found for residue (CYX)"）
   │
   ├─ 前几何（pre）            sg_sg_pre、dih_pre（CB–SG–SG–CB）
   │
   ├─ build_system()           9 个 force 对象：
   │                           · amber14-all.xml + implicit/gbn2.xml
   │                           · NoCutoff、constraints=None、rigidWater=False
   │                           · CustomBondForce   k_ss  = 1e5 kJ/mol/nm²，r0 = 2.03 Å
   │                           · CustomTorsionForce k_tor = 5000 kJ/mol（180° 周期）
   │                           · CustomExternalForce 主链重原子位置约束 k_bb = 1e5
   │
   ├─ LocalEnergyMinimizer.minimize(tol=10.0, maxIterations=5000)
   │
   ├─ 后几何（post）           sg_sg_post、cb_sg_sg_cb_post
   ├─ 能量分解                 E_complex / E_peptide_only / E_receptor_only
   │                           dE_interaction = E_complex − E_pep − E_rec
   └─ 写 PDB + reconstruction_log.csv 一行
```

工程要点：

1. **输出顺序决定可复现性**：`addMissingAtoms` 的内部循环依赖结构顺序，因此「上游文件的原子顺序」本身就是输入的一部分。
2. **`fx.missingResidues = {}`** 必须显式清空，否则 PDBFixer 会尝试补整段缺失残基，改变原子数与编号。
3. **CYX 必须以真实键存在**：OpenMM 会把 CYX 写成 `HETATM`，任何按 `ATOM` 过滤的读取端都会漏掉这对残基（§22）。
4. **`n_forces_system = 9`**（cyclic）是流程完整性的机械指纹；linear 为 7（无 SG–SG 键与二面角项）。

---

## 4. 闸门结果

| 闸门 | 判据 | 实测 | 结论 |
|---|---|---|---|
| **G1′** 环境可用 | OpenMM 可 `import`，至少一个平台能建 Context，平台名入日志 | OpenMM `8.6.0.dev-c6173db`、Python 3.10.22、numpy 2.2.6；CUDA 在列表中但加载失败（`CUDA_ERROR_UNSUPPORTED_PTX_VERSION 222`），可加载平台 = OpenCL / CPU / Reference；160 行 `openmm_platform` 全为 `OpenCL` 并已落盘 | **通过** |
| **G4** 子集先验 | Phase 2 判 `disulfide_plausible` 的 8 个 tag 在 Phase 3 中成键 ≥ 6/8 | **64/64 全部成键**（8 个 tag 各 8/8），远高于 6/8 阈值 | **通过** |
| **G5** linear 分离度 | linear 不应形成二硫键 | linear 160/160 ok、**0/160 成键**、Sγ–Sγ 17.532–36.013 Å（中位 26.130）；cyclic/linear 中位比 **12.25×**（2.133 Å vs 26.130 Å） | **PASS** |
| **G6** 无静默失败 | `error` 非空行数 = 0 | 160 行 `error` **全为空**；`status` = ok 159 + no_disulfide 1，且该 1 条是**物理结论**（起点撞受体）而非流程失败 | **通过** |

### 4.1 G4 口径说明（必须与历史记录区分）

本报告 G4 的数字取自**当前 CSV**（8 个 `p2_disulfide_plausible=True` 的 stem × 8 sample = 64 行）：

- 成键：**64/64**；`error` 非空：**0**；
- `sg_sg_dist` 范围 **2.005 – 2.338 Å（中位 2.088）**；`dE_interaction_kj` 范围 −149.8 – 354.6；
- post 二面角范围 **87.36 – 90.57°**。

> **注记（原值订正）**：历史文档中的「G4 = Sγ–Sγ 2.054–2.181 Å、sd 0.017、二面角 64.5–113.5°」出自 `--torsion-k 1000` 的**更早子集批次**。现行默认 `--torsion-k 5000` 把二面角强约束到 ±90° 附近，故分布显著收窄；闸门结论（**64/64 成键**）不变。此订正已同步至 §13 数据差异注记。

---

## 5. cyclic 160 全量统计

| 指标 | min | median | max | 说明 |
|---|---|---|---|---|
| 行数 | — | 160 | — | 20 stem × 8 sample |
| `status` | — | — | — | ok **159** / no_disulfide **1** / error **0** |
| 成键率 | — | — | — | **159/160 = 0.9938** |
| `fix_seed` | 20241127 ×160 | — | — | 全量固定 |
| `fix_platform` | Reference ×160 | — | — | 全量固定 |
| `openmm_platform` | OpenCL ×160 | — | — | 最小化后端 |
| `ss_applied` / `ss_torsion_applied` | True ×160 | — | — | — |
| `cyx_applied` / `ss_covalent_bond` | True ×160 | — | — | — |
| `n_hg_removed` | 2 ×160 | — | — | 每条恰好 2 个 Cys |
| `seq_match` | True ×160 | — | — | 序列与 FASTA 逐条一致 |
| `geom_reason` 非空 | 0 ×160 | — | — | 无几何拒绝理由 |
| `n_peptide` | 16 | 21 | 25 | — |
| `sg_sg_pre` | 3.278 | 9.004 | 14.326 | **全部 160 条 > 2.5 Å** |
| `sg_sg_post`（log，ok 159） | **2.006** | **2.126** | **2.487** | 重建脚本侧 |
| `sg_sg_dist`（verifier，ok 159） | **2.005** | **2.126** | **2.487** | 独立复算侧 |
| `cb_sg_sg_cb_post_abs`（ok） | 87.36° | 89.73° | 92.02° | **159/159 落在 60–120°** |
| `dih_pre` | −174.41° | 12.42° | 172.27° | 仅 **66/160** 落在 |60–120|° |
| `iface_contacts` | 24 | 54.5 | 119 | 4.0 Å 接触判据 |
| `min_iface_dist` | **1.772** | 2.771 | 3.272 | 仅 1 条 < 2.0 Å |
| `clash_flag=True` | — | — | — | **仅 1 条**（异常行） |
| `dE_interaction_kj`（ok） | −204.70 | −98.00 | 354.60 | 17 条为正值 |
| `dE_interaction_kj`（全 160） | −204.70 | −97.90 | 12464.40 | 异常行抬高了上界 |
| `dE_interaction_kcal`（全 160） | −48.92 | −23.40 | 2979.07 | — |
| `E_complex_kj`（ok） | −22154.4 | −18665.3 | −15307.7 | — |
| `n_atoms_system` | 2146 | 2240 | 2327 | — |
| `n_forces_system` | 9 ×160 | — | — | — |
| `bb_restrained_atoms` | 526 | 546 | 562 | 主链重原子约束数 |
| `n_atoms_receptor` | 1949 ×160 | — | — | — |
| `receptor_rmsd` | 0.315 | — | 0.319 | 115 对 CA |
| `wall_sec` | 3.8 | 6.6 | 14.4 | 单条耗时 |

### 5.1 三条必须写进报告的解释

1. **pre 与 post 的巨大落差是流程的产物，不是骨架的性质**。160 条 `sg_sg_pre` 全部 > 2.5 Å（最小 3.278 Å，中位 9.004 Å），说明 Phase 2 骨架**并不天然**把两个 Cys 摆成二硫键几何。0.9938 的成键率是「SG–SG 谐波约束 + 5000 步最小化 + 主链位置约束」**拉**出来的结果。任何「这些序列本来是二硫键稳定的」解读都是错的；本流程证明的是「在当前力场与约束下**可以被拉成**二硫键」。
2. **`dih_pre` 几乎是随机分布**（中位 12.42°，仅 66/160 落在 60–120° 的绝对区间），而 post 159/159 收敛到 87–92°。这直接体现了 `k_tor = 5000` 的强制力——也意味着**post 二面角几乎没有区分度**，不能用来给候选排序。
3. **接触数与界面能量基本无关**：`iface_contacts` 与 `dE_interaction_kj` 的 Pearson r 在 ok 组为 **−0.08**（全 160 组为 −0.031）。反例很硬：`cyclic_8 s1` 有 96 个接触，dE = **+354.6 kJ/mol（+84.7 kcal/mol）**；`cyclic_8 s7` 有 108 个接触，dE = **+296.1 kJ/mol（+70.8 kcal/mol）**。也就是说「贴得近」不等于「贴得好」，甚至有 17 条 ok 行的 dE 为正值。**接触数只能当描述量，不能当打分。**

---

## 6. linear 对照与分离度

| 指标 | cyclic（新口径） | linear（新口径，本轮重跑） |
|---|---|---|
| 行数 / status | 160 / ok 159 + no_disulfide 1 | 160 / `ok=160`，`err=0`，`no_disulfide=0`（linear 无该分支） |
| `error` 列 | 全空 | **全空** |
| `fix_seed` | 20241127 ×160 | **20241127 ×160** |
| `fix_platform` | Reference ×160 | **Reference ×160** |
| 列数 | 59 | **59**（双向差集为空，完全同构） |
| `n_forces_system` | 9 | **7**（linear 少 SS 谐波 + 二面角两项） |
| `cyx_applied` / `ss_applied` / `ss_covalent_bond` | True / True / True | **False / False / 空** |
| `disulfide_bonded` | True 159 / False 1 | **False ×160** |
| `disulfide_topology` | geometric_restraint | **none** |
| `sg_sg_pre` | 3.278 / 9.004 / 14.326 | 19.454 / 26.154 / 36.090 |
| `sg_sg_post` | **2.006 / 2.126 / 2.487**（ok 159） | **17.532 / 26.130 / 36.013** |
| `sg_sg_dist`（verifier） | 2.005 / 2.132 / 2.487 | 17.532 / 26.130 / 36.012 |
| 成键条数（≤2.5 Å） | 159 / 160 | **0 / 160** |
| `iface_contacts` | 24 / 54.5 / 119 | 12 / 51 / 141 |
| `E_complex_kj` | −22154.4 / −18654.4 / 1033510.9 | −23243.5 / −20039.7 / −12563.8 |
| `dE_interaction_kj` | −204.7 / −97.9 / 12464.4 | −237.3 / −129.3 / 2623.8 |
| `dE_interaction_kcal` | −48.92 / −23.40 / 2979.07 | −56.73 / −30.91 / 627.11 |

**分离度对比**：

| 指标 | cyclic | linear（新口径） | 比值 |
|---|---|---|---|
| `sg_sg_post` 中位 | 2.133 Å | 26.130 Å | **12.25×** |
| `sg_sg_post` 范围 | 2.006–9.189 Å | 17.532–36.013 Å | — |
| 成键条数 | 159/160 | 0/160 | — |
| `n_forces_system` | 9 | 7 | — |

判定阈值 2.5 Å 在两类之间留出了极大裕量（linear 最小值 17.532 Å 仍高出阈值 7 倍），G5 通过得很干净。

**口径说明（与历史区分）**：linear 160 条已于本轮按新口径重跑，`reconstruction_log.csv` 为 **59 列**，`fix_seed=20241127`、`fix_platform=Reference` 全量齐备，与 cyclic 双向差集为空。但 linear 仍为 `cyx_applied=False`、`ss_applied=False`、`ss_covalent_bond` 为空串、`n_forces_system=7`，即**不建二硫键、不施加 SS 约束**（这是对照组的设计目的，不是旧配置残留）。因此仍**不得**把 linear 与 cyclic 的 `dE_interaction` 放在同一张表里做横向比较（两者可用的 force 项不同：9 个 vs 7 个）。

> **旧口径（历史，已由新口径取代）**：首轮 linear 使用 57 列产物，无 `fix_seed`/`fix_platform`；其统计为 160/160 ok、0 成键、`sg_sg_post` **17.805–34.781 Å（中位 26.228）**、`iface_contacts` 11/52/118、`dE_interaction_kj` −228.8/−128.35/43.0。该组数字仅作可追溯性保留，正文一律采用上表新口径值。

值得一提的是，缺陷 A/B 修复前曾出现「linear 160/160 全 ok，而 cyclic 只有 145/160」的反差，那**大部分是判据与力场的假象**，不能读成「环肽更难」（§33 影响范围）。

---

## 7. 唯一异常行诊断

**`cyclic_diffused_ggc_cyclic_7` / sample 1** 是全表唯一一条非 ok 行，也是唯一 `clash_flag=True` 的行。

| 字段 | 值 |
|---|---|
| `status` / `status_geo` | `no_disulfide` / `no_ss,clash` |
| `sg_sg_pre` | **9.189 Å** |
| `sg_sg_post` / `sg_sg_dist` | **9.189 Å**（与 pre 完全相同） |
| `dih_pre` | **165.21°** |
| `cb_sg_sg_cb_post` / `_abs` | **165.21°**（与 pre 完全相同） |
| `E_complex_kj` | **1033510.9**（约 1.03×10⁶） |
| `dE_interaction_kj` | **12464.4** |
| `dE_interaction_kcal` | **2979.07** |
| `iface_contacts` | 53 |
| `min_iface_dist` | **1.772 Å**（全表最小） |
| `clash_flag` | True（全表唯一） |
| `error` / `geom_reason` | 空 / 空 |
| `wall_sec` | 7.7 |

### 7.1 诊断

这不是流程失败，而是**正确的否决**：

1. **Sγ 被建进了受体内部**。PDBFixer 补 SG 时该位点与受体原子最近距离只有 1.772 Å，远小于 2.0 Å 的 clash 判据，体系单点能量因此高达 10⁶ kJ/mol 量级。
2. **最小化零步返回**。L-BFGS 在起点梯度极大时，线搜索立即失败并返回当前点，于是 `sg_sg_post == sg_sg_pre`、`cb_sg_sg_cb_post == dih_pre`，且 `wall_sec` 只有 7.7 s（正常 3.8–14.4 s 的下沿）。这正是「零步最小化」的指纹。
3. **`error` 为空是正确的**：流程没崩，只是结论是「这条几何不可行」。把它记成 `no_disulfide` 而非 `error`，恰好满足 G6「不静默失败」的定义。

### 7.2 与缺陷 C 的区别（重要）

缺陷 C 时期的失败样本 `cyclic_8 s2` 表现**类似但不同**：当时 `sg_sg_pre = 7.543`，`e_complex ≈ 598099.9`，属于「起点随机跑飞」。修复后该行现在是：

- `sg_sg_pre = 6.840`、`dih_pre = 134.17°`、`sg_sg_dist = 2.083 Å`、`status = ok`。

三者与 ISSUES §33 记录的三次重复值（6.840038）**逐位一致**，证明确定性配置生效。而 `cyclic_7 s1` 的 9.189 Å 起点**在三次重复中是稳定的**（不像缺陷 C 那样 6.754/8.783/6.795 乱跳），所以它是**真实的几何冲突**，重跑也应该是同样结果。

### 7.3 建议

建议在校验脚本中增加 `min_stalled` 标志：`sg_sg_post == sg_sg_pre` 且 `dih_post == dih_pre` 且 `wall_sec` 处于下沿。该标志可零误报地识别「零步最小化」，把「几何不可行」与「最小化未启动」两类情形分开统计。当前数据里它只命中 1 行，与 `clash_flag` 完全重合。

---

## 8. 三个叠加缺陷与修复

修复前：`status_geo = no_ss,extra_ss` 共 **15/160（9.4%）**，`disulfide_bonded_rate = 0.9062`（145/160）。
修复后：**159/160 = 0.9938**。

关键反证：这 15 条的 `sg_sg_post` 全在 **2.068–2.540 Å**（距离达标）、`ss_covalent_bond=True`、`cyx_applied=True`、`n_cys_total=2`。距离对了却判失败，说明判据与力场各有 bug 且互相掩盖。

### 8.1 缺陷 A：二面角力常数小三个数量级

| 项 | 内容 |
|---|---|
| **现象** | 15 条 post 二面角停在 **17–59°**，全部低于 60° 下限；同期 ok 组为 60.0–118.8° |
| **根因** | `build_system()` 中 CB–SG–SG–CB 走 `CustomTorsionForce("0.5*k_tor*(1-cos(2*(theta-theta0_tor)))")`，而 SG–SG 谐波与主链位置约束都是 `k = 1e5 kJ/mol/nm²`。`k_tor = 100` 时二面角项被彻底淹没 |
| **修复** | `--torsion-k` 默认 100.0 → **5000.0**（[`scripts/14_sidechain_reconstruction_openmm.py:785`](rfpeptides-baseline/scripts/14_sidechain_reconstruction_openmm.py:785)） |
| **验证** | 9 条样本参数扫描见下表 |

| `--torsion-k` | 60–120° 内 | 实测分布 |
|---|---|---|
| 100（旧默认） | 5/9 | 17–98° |
| 1000 | 9/9 | 86–99° |
| **5000（新默认）** | **9/9** | **89–92°（收敛到理想 ±90）** |
| 20000 | 9/9 | 89.7–90.5°（过刚，几何有畸变风险） |

> 这正是 §4.1 中「64.5–113.5° 属于旧批次」的物理原因：那是 `k_tor ≈ 1000` 的散布形态。

### 8.2 缺陷 B：`extra_ss` 把设计的那一对算成额外二硫键

| 项 | 内容 |
|---|---|
| **现象** | 15 条 no_ss 全部同时带 `extra_ss`，但它们 `n_cys_total` 都是 2 |
| **根因** | 旧判据 `if n_ion_pairs > (1 if disulfide_bonded else 0)`。二面角不达标 → `disulfide_bonded=False` → 阈值从 1 掉到 **0** → **设计的那一对 Cys3–CysL 自己被算成「额外」** |
| **修复** | 改为与设计对逐对比对，且必须用**真实 resseq**（PDB 编号可能不从 1 开始）：拼接 `f"{pep_chain}{pep[2]['resseq']}"` 与 `f"{pep_chain}{pep[-1]['resseq']}"`，仅当 close_pairs 中出现该对才计入 `n_designed_close` |
| **验证** | 修复后 `extra_ss` 误报归零，160 行中 `n_ion_pairs > n_designed_close` 为 0 条 |

### 8.3 缺陷 C：Sγ 起点非确定性——两个独立随机源，只锁一个没用

| 项 | 内容 |
|---|---|
| **现象** | `cyclic_8 s2` 的 `sg_sg_pre` 与 `sg_sg_post` 完全相同（最小化没动它），`e_complex ≈ 598099.9 kJ/mol`；但单独跑该条、换 4 组参数（`--min-iters` 5000/20000 × `--bb-k` 1e5/1e3）**全部成功**，sg_post 2.043–2.145 |
| **根因** | poly-Gly 模板骨架上没有 SG，Cys3/CysL 的 Sγ 属于「缺失重原子」，由 `PDBFixer.addMissingAtoms()` 补出。该函数有**两个**独立随机源：（1）`LangevinIntegrator` 种子（`pdbfixer.py:1281-1283`），新原子间距 < 1.3 Å 时还会跑 10×200 步 Langevin 抖动（`pdbfixer.py:1308-1310`）；（2）`mm.Context(system, integrator)` **未指定平台**（`pdbfixer.py:1284-1287`）→ 落到 OpenCL，浮点归约顺序不定 |
| **修复** | [`fix_structure()`](rfpeptides-baseline/scripts/14_sidechain_reconstruction_openmm.py:129) 中 `fx.platform = _mm.Platform.getPlatformByName("Reference")` + `fx.addMissingAtoms(seed=seed)`；CLI 新增 `--fix-seed`（默认 20241127）与 `--fix-platform`（默认 Reference）；日志新增 `fix_seed` / `fix_platform` 两列 |
| **验证** | 见下表 |

同一输入 PDB、同一 `seed=20241127`，3 次重复的 Sγ–Sγ 起点：

| 平台 | 3 次重复 | spread |
|---|---|---|
| 默认（OpenCL） | 5.1421 / 5.1767 / 5.1622 | **0.0346** |
| **Reference** | **6.840038 ×3** | **0.000000** |
| Reference + `seed=None` | 6.767 / 9.497 | **2.730** |

修复后同一命令 3 次重复：`sg_sg_pre` 与 `dih_pre` **逐位一致**（6.84 / 134.17°）。当前 CSV 中 `cyclic_8 s2` 记录为 `sg_sg_pre = 6.840`、`dih_pre = 134.17°`、`sg_sg_dist = 2.083`，与上表吻合。

---

## 9. 能力边界表

| 用途 | 能否用 | 理由 | 关联 ISSUES |
|---|---|---|---|
| Sγ–Sγ 可行性筛查（能否成二硫键） | ✅ **可用** | 159/160 成键，post 距离 2.005–2.487 Å 全在 2.5 Å 内，二面角 159/159 在 60–120°；判据由独立脚本从 PDB 重算 | §33 A/B |
| 同一骨架下的候选相对排序 | ✅ **可用（弱）** | `dE_interaction` 在相同复合物、相同力场下可作相对量；但 r(接触, 能量) = −0.08，且 17 条为正值，排序只在「同 stem 内」有意义 | §28 |
| 跨骨架 / 跨 stem 的统一排序 | ⚠️ **谨慎** | 不同肽链长度（16–25）、不同原子数（2146–2327）导致绝对能量不可直接比；`rank_key` 因此只按几何一致性排序，不按能量 | §28 |
| 绝对结合自由能 ΔG_bind | ❌ **不可用** | 固定构象下单点能量差，无熵、无溶剂、无构象采样；量级差两个数量级 | §28、§30 |
| 与 Rosetta `dG_separated` 数值对比 | ❌ **不可用** | 不同力场、不同能量定义、不同参照态；`dE_interaction` 不含 `fa_rep`/`dslf_fa13` 的 Rosetta 分解结构 | §30 |
| rotamer 质量评估 | ❌ **不可用** | PDBFixer 的补原子是无侧链采样的快速放置，`addMissingAtoms` 只保证几何连通，不做 rotamer 搜索 | §33 C |
| 熵与溶剂效应 | ❌ **不可用** | `implicit/gbn2.xml` 是隐式溶剂，且本流程未做任何熵估计 | — |
| 跨力场合并统计 | ❌ **不可用** | 两套力场必须靠物理目录隔离（cyclic 与 linear 已是不同批次） | §30 |
| `hbonds_int` / `dSASA` 界面指标 | ❌ **未实现** | CSV 中 `total_score`/`fa_rep`/`dslf_fa13`/`dG_separated`/`dSASA`/`hbonds_int`/`nres_int` 列在 OpenMM 后端全为空 | §28 |
| 首尾共价闭环（head-to-tail cyclization） | ❌ **未构建** | 只做了 Cys–Cys 侧链二硫键，主链首尾未成键；所谓「环肽」指二硫键成环 | §33 |
| 接触数 / clash 判据 | ⚠️ **可用（需口径）** | 只用重原子，氢原子名需剥前导数字；`clash_flag` 阈值 2.0 Å，全表仅 1 条命中 | §23 |

---

## 10. 可复现性声明

1. **起点几何**：固定 `--fix-seed 20241127 --fix-platform Reference` 后，同一输入的 `sg_sg_pre` 与 `dih_pre` **逐位可复现**，spread = **0.000000**（6.840038 ×3）。
2. **残余抖动**：最小化走 OpenCL，`sg_sg_post` 仍有约 **0.008 Å** 的抖动（2.084 / 2.083 / 2.076），来源是 GPU 归约顺序。相对 2.5 Å 判定阈值属良性，不影响任何 `status` 结论。
3. **逐行可溯源**：每条记录都带 `fix_seed`、`fix_platform`、`openmm_platform`、`n_forces_system`、`bb_restrained_atoms`、`min_iters_cap` 等字段，可与日志一一对照。
4. **位级复现的前提**：需要 `--platform Reference`。若改用 OpenCL 做最小化，能量与坐标只保证到浮点噪声级，不保证逐位一致。
5. **分片是必需的**：单进程连续跑约 49 条后 OpenCL 上下文会累积到硬上限并报 `clCreateContext (-6)` / `CL_OUT_OF_HOST_MEMORY`（§32）。本批数据由 16 分片 × 10 job 产出，`--shards 16` 是复现条件的一部分，不是可选项。
6. **顺序依赖**：`addMissingAtoms` 的行为依赖输入 PDB 的原子顺序，因此上游组装脚本的输出顺序若改变，起点会变（种子固定也只能保证「同顺序同结果」）。

---

## 10.1 本轮重跑记录（可追溯）

两批数据使用**同一套参数**：

```bash
--samples all --shard-count 16 --platform OpenCL --fix-seed 20241127 --fix-platform Reference
```

| 对象 | 脚本 | 日志 | 分片 | 耗时 | 结果 |
|---|---|---|---|---|---|
| cyclic 160 | `scripts/14_sidechain_reconstruction_openmm.py` | `logs/62c_cyclic_fixseed.log` | 16 | 约 19 分钟 | 159/160 成键，`disulfide_bonded_rate=0.9938`，0 error |
| linear 160 | 同上 | `logs/62d_linear_fixseed.log` | 16 | 约 12 分钟 | 160/160 ok，0 成键，0 error |

日志末尾均为 `ALL DONE rc_all=0`，16/16 分片 `rc=0`；两批 `reconstruction_log.csv` 均为 **59 列**，`fix_seed=20241127`、`fix_platform=Reference` 全量齐备。校验阶段随后由 `scripts/12_verify_fullatom_outputs.py` 独立复算，产出 `verification_fullatom_openmm_{cyclic,linear}.{csv,json,md}`（各 61 列 / 160 行），其中 `disulfide_bonded_rate` 分别为 **0.9938** 与 **0.0**。

---

## 11. 遗留与后续

已完成项（移出待办）：

- ✅ **linear 新口径重跑** → 已完成，见 §10.1 与 §6。
- ✅ **两个 CSV 纳入 manifest** → 已完成，登记于 `docs/manifest.json` 的 `artifacts.phase3_fullatom_openmm`（含 `reconstruction_log_openmm_cyclic/linear`、`verification_fullatom_openmm_{cyclic,linear}_{csv,json,md}`、两个 PDB 目录联合指纹 `fullatom_pdbs_openmm_cyclic/linear`，`n_files` 各 160）与顶层 `phase3_fullatom` 统计块。

仍待办：

| # | 事项 | 执行方 | 命令 / 操作 | 预期产出 |
|---|---|---|---|---|
| 1 | 接入 Rosetta 后端（接口已预留，待凭据） | 计算 | 阻塞于学术 license 缺失；拿到凭据后按下方命令块执行 | `dG_separated`/`dSASA`/`hbonds_int` 与 `dE_interaction` 的**并列对照表**（不合并不排序） |
| 2 | rotamer 采样 | 开发 | 当前侧链放置为「晶体移植 + 最小化」，非 rotamer 搜索；需引入采样器（如 Rosetta Packer） | 具备 rotamer 质量评估能力，突破 §9 中「rotamer 质量评估 ❌」的限制 |
| 3 | 增加 `min_stalled` 标志 | 开发 | 在 `scripts/12_verify_fullatom_outputs.py` 的 `flags` 逻辑中加条件 | 能识别「零步最小化」，当前只命中 1 行 |
| 4 | 排查 `dE_interaction` 正值成因 | 分析 | 对 17 条正值行做 `E_pep` / `E_rec` 分项对比 | 判断是界面排斥还是肽内应变主导 |

**待办 1 的明确口径（接口已预留，待凭据）**

- 阻塞原因：**拿不到 PyRosetta 学术 license 凭据**；`scripts/10_setup_pyrosetta.sh`
  与 `scripts/11_sidechain_reconstruction.py` 已落地并有 exec 位，但从未成功执行。
- 拿到凭据后的确切命令（产物落 `outputs/fullatom_rosetta_<mode>/`，与 OpenMM 物理隔离）：

  ```bash
  bash scripts/13_run_fullatom_pipeline.sh --backend rosetta --mode cyclic --samples all --shards 16
  bash scripts/13_run_fullatom_pipeline.sh --backend rosetta --mode linear --samples all --shards 16
  ```

- 预期新增列：`dG_separated`（REU）、`dSASA`（Å²）、`hbonds_int`；与 OpenMM 的
  `dE_interaction` **并列对照、不合并不排序**（[`ISSUES.md`](ISSUES.md) §30，
  详见 [`docs/RUNBOOK.md`](RUNBOOK.md) §11.7）。

---

## 12. 典型结果

### 12.1 选取规则

- **A_best（≤5 条）**：`|sg_sg_post − 2.03| ≤ 0.05` 且 `|二面角 − 90| ≤ 0.6°` 且 `iface_contacts ≥ 70` 且 `dE_interaction_kcal ≤ −20`。
- **C_borderline（≤10 条）**：`sg_sg_post ≥ 2.472 Å`（距 2.5 Å 上界余量 ≤ 0.028 Å）。
- **D_rejected**：所有 `status ≠ ok`。
- **B_ok**：其余 ok 行。

> **注意**：`rank_key` 与 `category` 是**两套独立排序**。`rank_key` 只按「`|二面角−90|` 升序 → `sg_sg_post` 升序」编号（1–159，仅 ok 行），**不含能量**；因此 A 类行的 rank_key 可能是 37/124 这类数值，而 C 类行也可能排到 9/18。这是设计使然：几何一致性是硬指标，能量只作参考。

### 12.2 A 类：几何与能量同时达标（5 条）

| tag | s | 序列 | n | Sγ 起点 | Sγ 终点 | 二面角 | 接触 | E_complex | dE(kJ) | dE(kcal) | rank |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `cyclic_8` | 3 | `GGCEILEGWELLGASEEERKKC` | 22 | 8.945 | **2.047** | 89.85° | 80 | −19295.2 | −147.3 | **−35.2** | 37 |
| `cyclic_13` | 4 | `GGCMENFDEDVEKYKEDKLVPIC` | 23 | 3.879 | **2.031** | 90.57° | 98 | −19965.2 | −102.0 | **−24.4** | 124 |
| `cyclic_8` | 5 | `GGCPILEGWELLGASEEEQKKC` | 22 | 7.164 | 2.071 | 90.23° | 72 | −18522.4 | −136.1 | −32.5 | 56 |
| `cyclic_13` | 8 | `GGCMEDFDERVEKYKDDRLVPIC` | 23 | 7.870 | 2.074 | −89.53° | 95 | −21064.2 | −111.7 | −26.7 | 111 |
| `cyclic_8` | 8 | `GGCEILEGWELLGASEEERKKC` | 22 | 8.945 | **2.038** | 90.22° | 84 | −19229.7 | −125.5 | −30.0 | 53 |

`cyclic_8` s3 与 s8 **序列完全相同**（`GGCEILEGWELLGASEEERKKC`，22 aa），Sγ 起点也完全相同（8.945 Å），但终点分别为 2.047 / 2.038 Å、dE 分别为 −147.3 / −125.5 kJ/mol。这一点值得注意：**相同序列在同一起点下经最小化后仍可落入不同局部极小**，说明本流程的 `dE_interaction` 差异中有一部分来自构象落点而非序列本身——这也是它不能当绝对能量的直接证据。

### 12.3 B 类：可用但有明显短板（示例 3 条）

| tag | s | Sγ 终点 | 二面角 | 接触 | dE(kcal) | rank | 短板 |
|---|---|---|---|---|---|---|---|
| `cyclic_16` | 4 | **2.005** | 90.15° | 49 | 0.1 | 36 | 全表最近 Sγ，但能量几乎为零，界面无稳定化 |
| `cyclic_16` | 5 | 2.309 | **87.36°** | 65 | −24.1 | **159** | 二面角偏离 2.6°，几何排序全表最末 |
| `cyclic_9` | 1 | 2.283 | 89.33° | **24** | −3.9 | 133 | 接触数全表最低，界面贴合弱 |

另给两个**高接触但能量为正**的反例，用于说明「接触数不能当打分」：

| tag | s | 接触 | dE(kJ) | dE(kcal) | 说明 |
|---|---|---|---|---|---|
| `cyclic_8` | 1 | **96** | **+354.6** | **+84.7** | 接触多但净排斥，全表最大正 dE |
| `cyclic_8` | 7 | **108** | **+296.1** | **+70.8** | 接触数全表最高，能量仍为正 |

### 12.4 C 类：贴阈值（10 条，全部 sg ≥ 2.472 Å）

| tag | s | 序列 | n | Sγ 终点 | 余量 | 二面角 | 接触 | dE(kcal) | rank |
|---|---|---|---|---|---|---|---|---|---|
| `cyclic_10` | 1 | `GGCLEDKENFEKNKSC` | 16 | 2.475 | 0.025 | 89.66° | 32 | 6.4 | 84 |
| `cyclic_10` | 3 | `GGCLDDEKNKEKNASC` | 16 | 2.475 | 0.025 | −90.06° | 39 | 7.5 | 9 |
| `cyclic_10` | 4 | `GGCLSDKKNFKKNASC` | 16 | 2.486 | 0.014 | 89.67° | 34 | −8.9 | 81 |
| `cyclic_11` | 4 | `GGCLTKLKGPSVDEMLKEIGLC` | 22 | 2.485 | 0.015 | −92.02° | 43 | −46.5 | 155 |
| `cyclic_10` | 5 | `GGCLEDKENFEENSSC` | 16 | 2.475 | 0.025 | 89.69° | 35 | 1.0 | 73 |
| `cyclic_11` | 5 | `GGCLTKLKGPSVDEMLEEIGLC` | 22 | **2.487** | **0.013** | −92.00° | 47 | −47.6 | 154 |
| `cyclic_10` | 6 | `GGCLDDKENFEKNASC` | 16 | 2.477 | 0.023 | −90.09° | 36 | −1.8 | 19 |
| `cyclic_11` | 6 | `GGCLTKLKGPSVNEMLEEIGLC` | 22 | 2.487 | 0.013 | −91.99° | 43 | **−48.9** | 153 |
| `cyclic_10` | 7 | `GGCLEDKENFEKNASC` | 16 | 2.478 | 0.022 | 89.68° | 36 | 0.2 | 77 |
| `cyclic_10` | 8 | `GGCLEDKENFEKNKSC` | 16 | 2.472 | 0.028 | −90.09° | 38 | 6.2 | 18 |

三点观察：

1. **10 条 C 类全部来自 `cyclic_10`（7 条）与 `cyclic_11`（3 条）**，即集中在两个 stem，说明这是序列/骨架族层面的系统倾向，不是随机波动。
2. **`cyclic_11` 是「在地板上跳舞」的典型**：s6 的 dE = −48.9 kcal/mol 是全表最负值，但 Sγ 余量只有 0.013 Å。若阈值 ±0.02 Å 的数值噪声落在错误一侧，它会从「最佳能量」直接掉到 `no_disulfide`。**这正是不能把 `dE_interaction` 单独当排序依据的原因**——几何可行性优先。
3. `cyclic_10` s1 与 s8 序列相同（`GGCLEDKENFEKNKSC`），终点 2.475 / 2.472，都贴上界，进一步印证该族骨架把 Cys 摆得偏开。

### 12.5 D 类：唯一被拒绝的行

`cyclic_7` / s1，序列 `GGCEVSEEDSPEDRALEERYAPC`（22 aa），`status = no_disulfide`。详细诊断见 §7：Sγ 起点 9.189 Å 并撞入受体（`min_iface_dist = 1.772 Å`），最小化零步返回，`E_complex ≈ 1.03×10⁶ kJ/mol`。这是**正确的否决**，不是流程 bug。

### 12.6 Phase 2 的 8/20 `disulfide_plausible` 子集在 Phase 3 的结局

Phase 2 用 Cα 代理量给出 20 个 tag 中 8 个 `disulfide_plausible=True`（`cyclic_0, 4, 8, 13, 14, 15, 16, 19`）。Phase 3 用实测 Sγ 复核：

| tag | Phase 2 判定 | Phase 3 成键 | Sγ 范围 |
|---|---|---|---|
| `cyclic_0` | True | **8/8** | 2.071 – 2.108 |
| `cyclic_4` | True | **8/8** | 2.086 – 2.095 |
| `cyclic_8` | True | **8/8** | 2.038 – 2.150 |
| `cyclic_13` | True | **8/8** | 2.031 – 2.074 |
| `cyclic_14` | True | **8/8** | 2.081 – 2.116 |
| `cyclic_15` | True | **8/8** | 2.082 – 2.088 |
| `cyclic_16` | True | **8/8** | 2.005 – 2.338 |
| `cyclic_19` | True | **8/8** | 2.071 – 2.096 |

子集 64 条整体：`sg_sg_dist` 2.005 / **2.088** / 2.338；post 二面角 87.36 / 89.69 / 90.57°；`dE_interaction_kj` −149.8 / −99.0 / 354.6；`iface_contacts` 39 / 53 / 108。

**2×2 交叉表**（Phase 2 代理 vs Phase 3 实测）：

| | Phase 3 成键 | Phase 3 未成键 |
|---|---|---|
| **Phase 2 判 plausible** | **64 (TP)** | **0 (FP)** |
| **Phase 2 判 not plausible** | **95 (FN)** | **1 (TN)** |

一致率 **65/160 = 40.6%**。这个数字**很低，但不说明 Phase 2 错了**，因为两者问的问题不同：

1. Phase 2 的 Cα 代理是 `ca_1_to_L`（3.734–3.808 Å，20 条几乎恒定，无区分度）与 `ca_3_to_L`（5.032–10.16 Å，中位 7.506）。Cα 距离只反映「骨架大致朝向」，不反映 SG 的 rotamer 能否闭合。
2. Phase 3 的「成键」是**约束最小化拉出来的**结果（pre 全部 > 2.5 Å，中位 9.0 Å），它证明「可被拉成」而不是「本来就成」。
3. 因此 Phase 2 的 `plausible` 应理解为「**张力预警**」——`True` 意味着「值得优先试」，`False` **不排除**可行。95 条 FN 里绝大多数是「代理量给不出信号，但约束一拉就成」。
4. 唯一的 TN（`cyclic_7` s1）恰好是真实的几何冲突（撞受体），说明 Phase 2 在该条上的「不可行」判断在物理上是对的。

**可迁移的结论**：Cα 代理不能替代 Sγ 实测；若要保留 Phase 2 的预筛价值，应把 `plausible=False` 也送进全原子流程（成本可接受：单条 3.8–14.4 s），而不是直接剔除。

---

## 13. 数据核查注记

以下差异在核对过程中发现，**报告一律以文件为准**，并在此显式列出：

1. **G4 子集数值（已订正）**：历史记录为「64/64，Sγ 2.054–2.181 Å（sd 0.017），二面角 64.5–113.5°」；当前 CSV 实测为「**64/64 成键、0 error、seq_match 64/64**，Sγ（`sg_sg_dist`）**2.005–2.338 Å（中位 2.088）**，CB–SG–SG–CB 二面角 **87.36–90.57°**」。判定结论（通过）不变，原因是历史值出自 `--torsion-k 1000` 的更早子集批次；现行默认 `--torsion-k 5000` 把二面角强约束到 ±90° 附近，故分布显著收窄（§4.1 同注记）。
2. **`sg_sg_post` 最小值**：重建日志（`reconstruction_log.csv`）为 **2.006**，校验脚本（`sg_sg_dist`）为 **2.005**，同一行 `cyclic_16` s4。两者各自从 PDB 独立重算，末位差 0.001 Å 属正常的读写舍入差异；全表 49 行存在同类 0.001 级差异，**两列都对**，不可混用。
3. **`sg_sg_post` 中位数**：全部 160 行为 **2.133**（含异常行的 9.189），ok 子集 159 行为 **2.126**。G5 与正文一律采用 **2.126（ok 口径）**，因为异常行不参与「成键成功」的统计；G4 子集（64 行）单独为 **2.088**，见条目 1。
4. **`sg_sg_pre` 的分布**（历史记录未提及）：ok 子集 3.278 / 9.004 / 14.326 Å，**全部 160 条 pre 均 > 2.5 Å**。这是「成键由约束+最小化产生」这一结论的直接依据，建议后续报告固定引用。
5. **`dih_pre` 的分布**（历史记录未提及）：−174.41 / 12.42 / 172.27°，仅 **66/160** 落在 |60–120|° 内（post 为 159/159）。说明骨架的二面角初始态与目标态几乎无关。
6. **`iface_contacts` 与 `dE_interaction` 的相关性**（历史记录未提及）：ok 组 Pearson r = **−0.08**，且 **17 条 ok 行 dE 为正**（最大 `cyclic_8` s1 = +354.6 kJ/mol，96 个接触）。接触数不可作打分。
7. **`bb_restrained_atoms`**：范围 526–562（中位 546）。历史记录中的 538 只是其中一行的值，不是全局常量。
8. **linear 列数变更（57 → 59）**：`fullatom_openmm_linear/reconstruction_log.csv` 已由旧口径的 **57 列**（缺 `fix_seed`/`fix_platform`）升级为本轮新口径的 **59 列**，与 cyclic 双向差集为空；`fix_seed=20241127`、`fix_platform=Reference` 全量齐备，`error` 全空，`status` 全 `ok`。这是**配置差异而非缺陷**——linear 的 `cyx_applied=False`、`ss_applied=False`、`ss_covalent_bond` 为空串、`n_forces_system=7` 是「不建二硫键」对照组的既定设计。旧 57 列批次的统计（160/160 ok、0 成键、Sγ–Sγ 17.805–34.781 Å、中位 26.228）仅作历史保留，正文一律采用 §6 新口径值。
9. **G4 中位数的口径差**：任务书曾给出 G4 中位「2.090」，但按实际 `verification_fullatom_openmm_cyclic.csv` 的 64 行子集重算，`sg_sg_dist` 中位为 **2.088**（第 32/33 位均为 2.088，无歧义），故全文采用 **2.088**；范围 2.005–2.338 与原文一致。

---

## 14. 配套 CSV 说明

`outputs/phase3_candidates_typical.csv`：UTF-8、逗号分隔、1 行表头 + 160 行数据，共 **24 列**。

| 列名 | 含义 | 来源 / 格式 |
|---|---|---|
| `tag` | 任务标识（20 个 stem 各 8 sample） | `verification_fullatom_openmm_cyclic.csv` |
| `stem` | 骨架名（去掉 `cyclic_` 前缀后的主体） | 同上 |
| `sample` | 设计序号 1–8 | 同上 |
| `mode` | 恒为 `cyclic` | 同上 |
| `status` | `ok` / `no_disulfide` | 同上 |
| `sequence` | 该 sample 的第 N 条设计序列 | 从 `outputs/mpnn_fixed/cyclic_{stem}/seqs/cyclic_{stem}.fa` 取**第 sample 个含 `T=` 的记录**；native 行不计。160/160 与 `seq_fasta` 一致 |
| `n_peptide` | 序列长度 | 与 `sequence` 实际长度逐条核对一致 |
| `sg_sg_pre_A` | 最小化前 Sγ–Sγ 距离 | 3 位小数 |
| `sg_sg_post_A` | 最小化后 Sγ–Sγ 距离 | 取自校验侧 `sg_sg_dist`，3 位小数 |
| `cb_sg_sg_cb_pre_deg` | 最小化前二面角（有符号） | 3 位小数 |
| `cb_sg_sg_cb_post_deg` | 最小化后二面角（有符号） | 3 位小数 |
| `cb_sg_sg_cb_post_abs` | 最小化后二面角绝对值 | 3 位小数；排序与判定用此列 |
| `disulfide_bonded` | 是否成键 | `True` / `False` |
| `iface_contacts` | 4.0 Å 接触数 | 整数 |
| `e_complex_kj` | 复合物单点能量 | kJ/mol，1 位小数 |
| `dE_interaction_kj` | 界面能量差（kJ/mol） | 1 位小数；**固定构象单点差，非 ΔG** |
| `dE_interaction_kcal` | 同上（kcal/mol） | 1 位小数 |
| `ss_covalent_bond` | 是否建立真实 SG–SG 共价键 | `True` ×160 |
| `cyx_applied` | 是否做了 CYS→CYX | `True` ×160 |
| `fix_seed` | PDBFixer 随机种子 | `20241127` ×160 |
| `fix_platform` | PDBFixer 计算平台 | `Reference` ×160 |
| `category` | `A_best` 5 / `B_ok` 144 / `C_borderline` 10 / `D_rejected` 1 | 规则见 §12.1 |
| `rank_key` | 几何排序号 1–159（仅 ok 行；D 行留空） | 按 `|二面角−90|` 升序、再 `sg_sg_post` 升序编号 |
| `note` | 中文短注 | 例：「Sγ 2.475 Å 接近 2.5 Å 上界（余量 0.025 Å），成键但贴阈值」 |

自查结果：161 行（含表头）；`category` 计数 A=5 / B=144 / C=10 / D=1；所有 `status=ok` 行均有 `rank_key`，非 ok 行均无；`rank_key` 1–159 唯一；`sequence` 长度与 `n_peptide` 全表一致；唯一空列值为 D 行的 `rank_key`。
