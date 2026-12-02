# Phase 3 回退方案：OpenMM 全原子侧链重建（无 PyRosetta 凭据版）

> 触发原因：RosettaCommons 学术凭据暂时拿不到。用户决定 **先走 OpenMM 回退路线完成侧链重建**，
> PyRosetta 打分后续再补。
>
> 本文件是 `plans/ggc-fullatom-sidechain-plan.md` 的**执行替代分支**，不是推翻它。
> 原计划的输入契约、受体移植算法、几何判据、脚本 12 全部保留；只替换「侧链构建 + 能量评估」这一层。

---

## 0. 决策前提

| 项 | 原计划（PyRosetta） | 本回退方案（OpenMM） |
|---|---|---|
| 侧链构建 | `MutateResidue` + `PackRotamersMover` | 残基模板重建 + 能量最小化 |
| 二硫键 | `AtomPairConstraint` + `DihedralConstraint` + `dslf_fa13` | `CustomBondForce` + `CustomTorsionForce` + 可选 CYX 共价拓扑 |
| 界面打分 | `InterfaceAnalyzerMover` → `dG_separated`（REU） | 复合物/分离态势能差 → `dE_interaction`（kJ/mol、kcal/mol） |
| 许可 | 需学术凭据 | 无 |
| 状态 | 阻塞 | 可执行 |

**科学诚信约束（必须贯穿到文档与列名）：**
`dE_interaction` 是**固定构象下的力场相互作用能**，不是结合自由能，与 Rosetta `dG_separated` **不可数值比较、不可混排**。
所有 OpenMM 结果在产品文档中一律标注 `backend=openmm` 且 `provisional`，PyRosetta 到位后需重打分并出对照表。

---

## 1. 现状核实（已完成、可直接复用）

- `scripts/11_sidechain_reconstruction.py` 中**全部纯 numpy 层**已通过实测，与打分后端无关：
  - `parse_pdb_chains` / `chain_ca` / `chain_seq`
  - `nw_align`（BLOSUM62 + 仿射缺口）
  - `kabsch` / `apply_rt` / `rmsd`
  - `read_designs`（过滤 `T=` 原生记录）
  - `build_jobs`（`tag = f"{mode}_{stem}"`，路径拼接正确）
  - `resolve_subset`（disulfide8 子集解析）
  - `graft_receptor`（受体侧链移植，返回 `R,t,pairs,receptor_rmsd,identity_pct,graft_mode,degraded`）
  - **G2 已通过**：115/115 对、100.0% 一致性、骨架 RMSD 0.317–0.318 Å ⇒ 全部走 `transplant`，无降级
- `scripts/11 --dry-run` 全量 cyclic **160/160 通过**，linear 抽样通过，长度分布与 Phase 2 完全一致
- `scripts/12_verify_fullatom_outputs.py` 是**纯 numpy**，与后端无关，**无需改动即可复用**
- `scripts/13_run_fullatom_pipeline.sh` 五档驱动 + `count_errors` 静默失败防护已就绪
- 环境：`rfpeptides_pyrosetta` = Python 3.10.22，已装 numpy 2.2.6；已加 `unset PYTHONPATH` + `PYTHONNOUSERSITE=1` 隔离
  （本机全局 `PYTHONPATH` 指向 `/opt/ros/jazzy/lib/python3.12/site-packages`，会遮蔽本环境，已确认并修复）
- `rfpeptides` env 历史确认：**无 openmm / pdbfixer / parmed**，需新装（无许可要求）
- 输入契约未变：40 个 tag × 8 sample = 320 条；20 cyclic + 20 linear 骨架

### 仍然成立的三个物理事实
1. RFdiffusion 输出的**两条链都只有主链**（受体 115 残基同样缺侧链）⇒ 受体必须移植，不能靠 OpenMM「补」。
2. 受体与晶体链 A 靠**序列比对**绑定（115/115、100%），不能按编号硬对。
3. 二硫键判据分两层：Phase 2 的 Cα ≤ 6.5 Å 代理 **不等于** Phase 3 的 Sγ 实测。

---

## 2. OpenMM 能做什么 / 不能做什么（边界表）

| 能力 | 可行性 | 说明 |
|---|---|---|
| 从主链生成侧链重原子 | ✅ `PDBFixer.addMissingAtoms()` 按残基模板对内坐标拟合并放置 | 前提：先把肽链 `GLY` 重命名为设计残基名 |
| 消解移植/重建引入的原子碰撞 | ✅ `LocalEnergyMinimizer` + 位置约束 | 受体重原子加谐振子约束（等价原计划 `CoordinateConstraint`） |
| 溶剂效应 | ✅ `implicit/gbn2.xml`（GB-Neck2），0.15 M 离子强度，无截断 | 固定构象评估用隐式溶剂是标准做法 |
| 二硫键几何约束 | ✅ `CustomBondForce`(SG–SG, k, r0=2.03 Å) + `CustomTorsionForce`(CB-SG-SG-CB, ±90°) | 与 Rosetta 的约束形式等价 |
| 二硫键**共价**拓扑 | ⚠️ 可行但要额外步骤 | `addHydrogens(variants=[... 'CYX' ...])` + `Topology.addBond(SG,SG)`；失败则退回纯几何 |
| 结合自由能 / ΔG | ❌ | 只能给固定构象的 `ΔE`；**不得**与 `dG_separated` 并列 |
| 氢键计数 `hbonds_int` | ⚠️ 可近似（距离+角度阈值自算） | 与 Rosetta 定义不同，列名必须区分 |
| 疏水溶剂可及面积 `dSASA` | ✅ 可自算（Shrake–Rupley 或 `openmm.app` 无现成 API，需自实现） | 成本较高，列为**可选**，默认关闭 |

---

## 3. 架构

```mermaid
graph TD
    A[Phase2 骨架 PDB: 双链仅主链] --> B[脚本 11 纯 numpy 层: 解析/比对/移植]
    C[7zkr 晶体链A 全原子] --> B
    D[mpnn_fixed FASTA 8条设计] --> B
    B --> E[脚本 14 OpenMM 层]
    E --> E1[肽链 GLY 重命名为设计残基]
    E1 --> E2[PDBFixer.addMissingAtoms 建侧链]
    E2 --> E3[加 SG-SG 与二面角约束]
    E3 --> E4[受体位置约束 + 最小化]
    E4 --> E5{可选 CYX 共价拓扑}
    E5 --> E6[复合物与分离态势能差 dE_interaction]
    E6 --> F[outputs/fullatom_openmm_MODE]
    F --> G[脚本 12 纯 numpy 几何校验]
    G --> H[脚本 13 五档驱动 + 错误计数]
```

关键点：**脚本 14 不重写输入层**，通过 `importlib` 以模块方式加载脚本 11 的纯 numpy 函数，
保证两条后端走完全相同的任务枚举、受体移植和门控逻辑。若重构为共享模块，
用「脚本 11 `--dry-run` 仍 160/160」作为回归闸门。

---

## 4. 文件职责

| 文件 | 动作 | 说明 |
|---|---|---|
| `scripts/fullatom_common.py` | **新增** | 从脚本 11 抽出的纯 numpy 层（解析、比对、Kabsch、移植、任务枚举、子集解析） |
| `scripts/11_sidechain_reconstruction.py` | **改** | 改为从 `fullatom_common` 导入；Rosetta 层不变；回归闸门 = dry-run 160/160 |
| `scripts/14_sidechain_reconstruction_openmm.py` | **新增** | OpenMM 后端；输出列与脚本 11 同构，Rosetta 专属列留空 |
| `scripts/12_verify_fullatom_outputs.py` | **微调** | 报告里透出 `backend` 列并新增 energy 列；几何判据一行不改 |
| `scripts/13_run_fullatom_pipeline.sh` | **改** | 加 `--backend openmm|rosetta`，决定调用 14 还是 11 与输出目录 |
| `scripts/15_setup_openmm.sh` | **新增** | 装 openmm + pdbfixer（conda-forge 镜像优先，pip 兜底），4 项自检，写 `env/openmm-info.txt` |
| `scripts/10_setup_pyrosetta.sh` | 保留 | 凭据到位后随时接回，不做改动 |
| `outputs/fullatom_openmm_cyclic/` `..._linear/` | 新增 | 与将来的 `fullatom_rosetta_*` 并列，避免互相覆盖 |

---

## 5. 脚本 14 实现要点（7 步）

1. **装配**：用 `fullatom_common.graft_receptor` 得到受体全原子坐标并写临时 PDB；
   肽链只保留 N/CA/C/O，`GLY`→设计残基名（Cys 位先保持 `CYS`，不要用 `CYD`，OpenMM 不认）。
2. **建侧链**：`PDBFixer` 加载临时 PDB → `findMissingResidues()`（应无）→ `findMissingAtoms()` → `addMissingAtoms()`。
   若某残基模板缺失 → 该 job `status=error` 并写明确错误串（**禁止静默**）。
3. **加氢与力场**：`Modeller.addHydrogens(forcefield, pH=7.0, variants=<Cys3/CysL 设为 'CYX'>)`；
   `ForceField('amber14-all.xml','implicit/gbn2.xml')`。
4. **约束**：
   - 二硫键：`CustomBondForce('0.5*k*(r-r0)^2')`，`r0=0.203 nm`（OpenMM 用 nm），k 取 100000 kJ/mol/nm²；
   - 手性：`CustomTorsionForce` 在 CB–SG–SG–CB 上加 ±90° 谐振子（两个周期都允许）；
   - 受体：`CustomExternalForce` 对移植得到的重原子加位置约束，`k=1000 kJ/mol/nm²`（`bb_sd` 映射）。
5. **最小化**：`LocalEnergyMinimizer.minimize(ctx, tolerance=10 kJ/mol/nm, maxIterations)`，平台优先级
   `CUDA → OpenCL → CPU`，**把实际使用的平台写进日志与 CSV**（provenance）。
6. **共价拓扑（可选分支）**：`addHydrogens(variants='CYX')` 成功后 `topology.addBond(SG_i, SG_j)`，
   `createSystem` 成功 ⇒ `disulfide_topology=bonded_covalent`；失败则回退 `restrained_geometric` 并记录原因。
7. **能量**：在同一坐标、同一力场下分别算
   `E_complex`、`E_peptide_only`（`Context` 只保留肽链原子，不重新最小化）、`E_receptor_only`
   ⇒ `dE_interaction = E_complex - E_pep - E_rec`，同时给 kJ/mol 与 kcal/mol。
   `dG_separated / dSASA / hbonds_int / interface_sc / total_score / fa_rep / dslf_fa13` 全部留空。

---

## 6. 输出列契约（与脚本 11 同构 + 3 个新列）

沿用脚本 11 的 33 列，改动：

| 列 | 变化 |
|---|---|
| `scoring_backend` | **新增**，`openmm` 或 `rosetta` |
| `openmm_platform` | **新增**，`CUDA` / `OpenCL` / `CPU` |
| `dE_interaction_kj` / `dE_interaction_kcal` | **新增** |
| `dG_separated` / `dSASA` / `hbonds_int` / `interface_sc` / `total_score` / `fa_rep` / `dslf_fa13` | OpenMM 后端下**空值**（非 0，避免误读） |
| `disulfide_topology` | 取值 `bonded_covalent` / `restrained_geometric` / `none` |
| `sg_sg_post` / `cb_sg_sg_cb_post` / `cb_sg_sg_cb_post_abs` | 不变（仍带 `_abs` 规避符号约定差异） |

脚本 12 的 `disulfide_bonded` 判据**仍用几何**（Sγ ≤ 2.5 Å 且 |二面角| ∈ [60°,120°]），
这样 OpenMM 与 Rosetta 两套结果可与 Phase 2 的 Cα 代理做同一张 2×2 交叉表。

---

## 7. 闸门（替换原 G1，其余沿用）

| 闸门 | 判据 | 失败处置 |
|---|---|---|
| **G1′** 环境 | `import openmm, pdbfixer` 成功；`amber14-all.xml` + `implicit/gbn2.xml` 可加载；对 7zkr 晶体 `createSystem` 成功；平台名已记录 | 修环境或降级到 pip wheel |
| **G2** 受体映射 | 中位 RMSD < 0.5 Å（上限 1.0），一致性 ≥ 99% | **已通过**（0.317 Å / 100%） |
| **G3** 单条冒烟 | 1 个 design 全链路成功，侧链原子数 > 0，Cys3/CysL 有 SG | 定位到具体步骤 |
| **G4** 子集 | disulfide8 中 `disulfide_bonded` ≥ **6/8** | 反思侧链构建与约束强度 |
| **G5** 分离度 | linear 对照组 `sg_sg_post` 中位数显著大于 cyclic（≥ 2 Å 差距） | 说明约束或构象不对 |
| **G6** 无静默失败 | `error` 行数 = 0，或每行都带非空 `error` 串 | 立即修，不进入下一步 |

---

## 8. 决策点

- **D1** OpenMM 装在哪个环境？
  推荐：装进已有的 `rfpeptides_pyrosetta`（作为统一的「全原子后端环境」，将来 PyRosetta 也装这里，两者无冲突），
  省一次 1.5 GB 环境复制；备选：新建 `rfpeptides_fullatom`（语义更干净但多占磁盘）。
- **D2** 二硫键是否追共价拓扑？
  推荐：先跑通 `restrained_geometric`（必成），同一 job 内再尝试 `bonded_covalent`；
  不因共价失败而中断，但**必须在 CSV 与报告中显式标注**。
- **D3** 是否要 `dSASA`？
  推荐：**不做**。OpenMM 无现成 API，自实现 Shrake–Rupley 收益低、易出错，留给 PyRosetta 的 `InterfaceAnalyzerMover`。
- **D4** 输出目录拆分方式？
  推荐：`outputs/fullatom_{backend}_{mode}`，两后端并列，便于日后出对照表。
- **D5** 头尾环化肽键是否显式建键？
  推荐：**不建**。原 Rosetta 计划也未建；Phase 2 的 ring closure 是几何判据（Cα1–CαL ≤ 5.7 Å）。
  两后端保持一致，才具备可比性；此点写入 ISSUES 作为已知限制。
- **D6** 是否重构 `fullatom_common.py`？
  推荐：**重构**，以「脚本 11 dry-run 仍 160/160」为回归闸门，换取两后端输入层零分叉。

---

## 9. 风险与已知限制（预写 ISSUES §21–§27 草稿）

1. `dE_interaction` 非结合自由能，与 Rosetta `dG_separated` 不可比；结论必须标 `provisional`。
2. PDBFixer 侧链来自**理想模板内坐标**对齐，不是 rotamer 采样；对拥挤界面可能给出次优构象，
   仅经最小化消解碰撞，**不等于 packer 的全局优化**。
3. CYX 共价拓扑在 OpenMM 中需手工 `addBond`；漏建会导致 SG 价键不饱和而报错，已在 G1′ 自检覆盖。
4. 头尾环化仅为几何闭合，未建共价肽键（D5）。
5. 隐式溶剂 GB-Neck2 与 Rosetta `ref2015`（含 `dslf_fa13`、Lazaridis–Karplus 隐式溶剂）是**两套不同能量模型**。
6. 0.00 occupancy 在 OpenMM 路径不构成问题（`PDBFile` 不丢原子），这是相对 Rosetta 路径的一个**行为差异**，
   已写入文档以免后人误判。
7. `hbonds_int` 在 OpenMM 路径一律留空，不造假数据。

---

## 10. 执行顺序

1. G1′：写 `scripts/15_setup_openmm.sh` → 装依赖 → 4 项自检 → `env/openmm-info.txt`
2. 抽 `fullatom_common.py`，改脚本 11 导入 → 回归：`--dry-run` 必须仍 **160/160**
3. 写 `scripts/14_sidechain_reconstruction_openmm.py` → 单条 G3 冒烟
4. 改脚本 13 加 `--backend` → 跑 disulfide8 子集 → 复核 G4
5. 跑 cyclic 全量 160 + linear 对照 160 → 复核 G5、G6
6. 脚本 12 出报告（geometry + 2×2 交叉表 + `backend` 列）
7. 文档：ISSUES §21–§27、RUNBOOK §11、README 入口、manifest 收录 10/11/12/13/14/15
8. 凭据到位后：脚本 10 → 脚本 13 `--backend rosetta` → 出 openmm vs rosetta 对照表
