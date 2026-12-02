# results/ — 结果文件与列语义速查

本目录收录 Phase 2/Phase 3 的**已核实最终产物**，全部由
[`scripts/12_verify_fullatom_outputs.py`](../scripts/12_verify_fullatom_outputs.py) 独立复算或由
[`scripts/14_sidechain_reconstruction_openmm.py`](../scripts/14_sidechain_reconstruction_openmm.py) 重建生成。
所有文件均为源项目的**逐字节副本**（sha256 一致），审计记录见
[`checksums/SOURCE_MTIMES.txt`](checksums/SOURCE_MTIMES.txt)。

> **使用前必读第 3 节的三条免责口径。** 本目录的数字**不能**当作结合自由能使用。

---

## 1. 目录总表

| 子目录 / 文件 | 内容 | 来自阶段 / 脚本 | 关键列或字段 |
|---|---|---|---|
| `phase3/cyclic/reconstruction_log.csv` | cyclic 160 条全原子重建日志（**59 列**，含表头） | Phase 3，`14_sidechain_reconstruction_openmm.py` | `status`、`sg_sg_pre`、`sg_sg_post`、`disulfide_bonded`、`dE_interaction_kj` |
| `phase3/cyclic/verification.{csv,json,md}` | cyclic 独立几何/能量校验三件套（CSV **61 列**） | Phase 3，`12_verify_fullatom_outputs.py` | `status_geo`、`sg_sg_dist`、`iface_contacts`、`dE_interaction_kcal` |
| `phase3/linear/reconstruction_log.csv` | linear 对照组 160 条全原子重建日志（**59 列**，与 cyclic 同构） | Phase 3，`14_sidechain_reconstruction_openmm.py` | 同 cyclic；`disulfide_bonded` 全 False |
| `phase3/linear/verification.{csv,json,md}` | linear 独立校验三件套（CSV **61 列**） | Phase 3，`12_verify_fullatom_outputs.py` | 同 cyclic |
| `phase3/candidates_typical.csv` | Phase 3 候选明细表（**24 列 / 160 数据行**），带人工分类与排名 | Phase 3 汇总（构建脚本未入库，口径见 `docs/PHASE3_SUMMARY.md`） | `category`、`rank_key`、`note` |
| `phase2/verification_template_{cyclic,linear}.{csv,json,md}` | Phase 2 模板骨架校验三件套 | Phase 2，`09_verify_template_outputs.py` | `all_passed`、`ca_1_to_L`、`ring_closure_ok`、`plddt_final_mean` |
| `phase2/smoke/verification_smoke.{csv,json,md}` | Phase 1 冒烟校验三件套（1 个 design） | Phase 1，`05_verify_outputs.py` | `pdb_len_in_16_25`、`contigs_ok`、`all_passed` |
| `phase2/smoke/logs/smoke_linear_log.csv` | linear 冒烟重建日志（源 `_smoke_lin/`，**57 列**旧口径，1 数据行） | Phase 3 冒烟，`14_...openmm.py` | `status`、`sg_sg_pre`、`dE_interaction_kj`（无 `fix_seed`/`fix_platform`） |
| `phase2/smoke/logs/g3_openmm_log.csv` | G3 冒烟重建日志（源 `_g3_openmm/`，**57 列**旧口径，8 数据行） | Phase 3 冒烟，`14_...openmm.py` | 同上 |
| `phase2/sequences/mpnn/*.fa` | Phase 2 ProteinMPNN 设计序列（10 个 stem × 每文件 8 设计 + 1 native） | Phase 2，`06_run_proteinmpnn.sh` | FASTA，`T=` 设计记录 |
| `phase2/sequences/mpnn_fixed/*.fa` | 固定回填模板后的 MPNN 设计序列（40 个 stem） | Phase 2，`08_run_proteinmpnn_fixed.sh` | FASTA |
| `phase2/sequences/specs/*.jsonl` | MPNN `tied_positions` 规格（40 个，逐行 JSON） | Phase 2，`08_run_proteinmpnn_fixed.sh` | 每行一个 JSON 对象 |
| `checksums/SOURCE_MTIMES.txt` | 每个被复制文件在源项目中的 `<sha256>  <源相对路径>  <bytes>` | 本段生成 | 审计用，便于核对 release == 源项目 |

文件规模：**112 个文件 / 约 1.7 MB**（40 `.jsonl`、40+10 `.fa`、10 `.csv`、6 `.md`、5 `.json`、1 `.txt`）。
（`results/README.md` 与 `checksums/SOURCE_MTIMES.txt` 为新增；其余 110 个文件为源项目逐字节副本。）

---

## 2. CSV 列语义速查

### 2.1 `reconstruction_log.csv`（cyclic / linear **均为 59 列**）

> ⚠️ **与最初需求说明的差异**：需求文档写「61 列 cyclic / 59 列 linear」，实测**两者都是 59 列**；
> 61 列的是同目录的 `verification.csv`。以下解释以**实际表头**为准。

表头顺序（`head -1` 实测）：

```
tag, stem, sample, mode, status, scoring_backend, pep_chain, rec_chain, n_peptide,
n_receptor, seq_matches_fasta, receptor_aligned_pairs, receptor_identity_pct,
receptor_rmsd, graft_mode, receptor_atoms_set, n_atoms_assembled,
n_pep_atoms_assembled, n_rec_atoms_assembled, n_grafted_residues,
missing_residue_segments, nonstandard_residues, residues_with_missing_atoms,
missing_atoms_added, missing_terminals_added, fix_atoms_in, fix_atoms_heavy,
fix_atoms_total, fix_seed, fix_platform, n_atoms_system, n_forces_system,
ss_applied, ss_torsion_applied, cyx_applied, n_hg_removed, ss_covalent_bond,
bb_restrained_atoms, min_iters_cap, sg_sg_pre, dih_pre, sg_sg_post,
cb_sg_sg_cb_post, cb_sg_sg_cb_post_abs, disulfide_bonded, disulfide_plausible,
geom_reason, disulfide_topology, e_complex_kj, e_peptide_kj, e_receptor_kj,
dE_interaction_kj, dE_interaction_kcal, n_atoms_peptide, n_atoms_receptor,
openmm_platform, out_pdb, wall_sec, error
```

关键列：

| 列 | 类型 | 含义 |
|---|---|---|
| `tag` | str | 作业标识 `{mode}_{stem}`，如 `cyclic_diffused_ggc_cyclic_0`；`stem` 为其主干，`sample` 为 0–7 采样号 |
| `stem` / `sample` | str / int | Phase 2 骨架名 / 该骨架下的第几个 MPNN 采样 |
| `mode` | str | `cyclic` 或 `linear` |
| `status` | str | `ok`（成功）/ `no_disulfide`（起点撞受体等物理结论，非流程失败）/ 其他错误码 |
| `scoring_backend` | str | `openmm`（本目录全部为 openmm 后端） |
| `n_peptide` / `n_receptor` | int | 肽链 / 受体残基数（本批 16–25 / 115） |
| `seq_matches_fasta` | bool | 重建后的肽链序列是否与 MPNN FASTA 逐条一致 |
| `receptor_identity_pct` / `receptor_rmsd` | float | graft 后受体与晶体结构的比对 identity / Cα RMSD |
| `n_atoms_assembled` | int | 组装后复合物重原子数 |
| `missing_atoms_added` / `missing_terminals_added` | int | PDBFixer `addMissingAtoms` 补齐的原子 / 端基数 |
| `fix_atoms_in` / `fix_atoms_heavy` / `fix_atoms_total` | int | 建体系时因缺原子等修复的原子计数分解 |
| `fix_seed` | int | PDBFixer 随机种子（本批恒为 **20241127**） |
| `fix_platform` | str | PDBFixer 平台（本批恒为 **Reference**，锁定浮点归约顺序） |
| `n_atoms_system` / `n_forces_system` | int | OpenMM `System` 的原子数 / 力项数（cyclic 9，linear 7） |
| `ss_applied` / `ss_torsion_applied` | bool | 是否施加 SG–SG 谐波距离约束 / SG–CB–CB–SG 二面角约束 |
| `cyx_applied` | bool | 是否把 CYS 重命名为 CYX 并删 HG（cyclic True / linear False） |
| `n_hg_removed` | int | 删除的 HG（Cys 硫氢）原子数（cyclic 每条 2） |
| `ss_covalent_bond` | bool / 空 | 是否在 Topology 上真实 `addBond(SG, SG)`（linear 为空串） |
| `bb_restrained_atoms` | int | 主链位置约束涉及的原子数 |
| `min_iters_cap` | int | 最小化迭代上限（本批 5000） |
| `sg_sg_pre` | float (Å) | **最小化前**两个 Cys Sγ–Sγ 距离（起点几何） |
| `dih_pre` / `sg_sg_post` / `cb_sg_sg_cb_post` | float | 最小化前二面角 / 最小化后 Sγ–Sγ 距离 / 最小化后 CB–SG–SG–CB 二面角（角度绝对值见 `cb_sg_sg_cb_post_abs`） |
| `disulfide_bonded` | bool | 最小化后 Sγ–Sγ 是否 ≤ 2.5 Å（成键判据） |
| `disulfide_plausible` | bool | 二面角是否落在合理区间（60–120° 一类判据） |
| `geom_reason` | str | 几何拒绝理由（为空表示无） |
| `disulfide_topology` | str | 二硫键拓扑描述（如 `none` / `SS1`） |
| `e_complex_kj` / `e_peptide_kj` / `e_receptor_kj` | float (kJ/mol) | 同一构象下复合物 / 肽链 / 受体单点能 |
| `dE_interaction_kj` | float (kJ/mol) | `E_complex − E_peptide − E_receptor`，**不是结合自由能**（见 3.1） |
| `dE_interaction_kcal` | float (kcal/mol) | 上式的 kcal/mol 换算 |
| `n_atoms_peptide` / `n_atoms_receptor` | int | 各组分原子数（用于能量分解） |
| `openmm_platform` | str | 最小化所用 OpenMM 平台（本批 OpenCL） |
| `out_pdb` | str | 输出复合物 PDB 路径（相对于源项目根） |
| `wall_sec` | float | 单条耗时（秒） |
| `error` | str | 错误信息；空串表示无错误（160 行全空） |

**需求文档中提到但本表不存在的列**：`sequence`（序列只在 `candidates_typical.csv` 与 FASTA 中）、
`iface_contacts`（只在 `verification.csv` 与 `candidates_typical.csv` 中）、`flags`（本表用 `geom_reason` /
`disulfide_plausible` 表达）、`cb_sg_sg_cb_pre` / `cb_sg_sg_cb_post`（本表为 `cb_sg_sg_cb_post` 与
`cb_sg_sg_cb_post_abs`；"pre" 版只在 `candidates_typical.csv` 的 `cb_sg_sg_cb_pre_deg`）。

### 2.2 `verification.csv`（cyclic / linear **均为 61 列**）

关键列（实际表头）：

| 列 | 含义 |
|---|---|
| `tag` / `stem` / `sample` / `mode` | 与重建日志同名同义 |
| `status` / `status_geo` | 重建状态 / **几何校验状态**：`ok` 或 `chains=…`、`no_pdb` 等异常码 |
| `seq_match` / `seq_fasta` / `seq_pdb` | 序列一致性布尔 / FASTA 序列 / 从 PDB 回读的序列 |
| `sg_sg_dist` | 从产物 PDB **独立重算**的 Sγ–Sγ 距离（Å） |
| `cb_sg_sg_cb` | 独立重算的 CB–SG–SG–CB 二面角 |
| `disulfide_bonded` | 独立重算的成键判据（≤ 2.5 Å） |
| `n_ion_pairs` / `ion_pairs` | 离子对计数 / 明细 |
| `n_cys_total` | 总 Cys 数 |
| `iface_contacts` / `min_iface_dist` / `clash_flag` | 肽–受体界面重原子接触数 / 最近接触距离（Å）/ 是否 < 2.0 Å 冲突 |
| `receptor_rmsd` / `receptor_identity_pct` / `graft_mode` | graft 质量指标 |
| `total_score` / `fa_rep` / `dslf_fa13` / `dG_separated` / `dSASA` / `hbonds_int` / `nres_int` | Rosetta 打分列——**OpenMM 后端本批全为空** |
| `e_complex_kj` / `e_peptide_kj` / `e_receptor_kj` / `dE_interaction_kj` / `dE_interaction_kcal` | 同重建日志 |
| `openmm_platform` / `wall_sec` | 平台 / 耗时 |
| `receptor_atoms_set` / `receptor_atoms_missing` | 受体原子覆盖情况 |
| `p2_ca_1_to_L` / `p2_ca_3_to_L` / `p2_disulfide_plausible` / `p2_ring_closure_ok` / `p2_plddt_final_mean` | Phase 2 Cα 代理指标并入 |
| `out_pdb` / `error` | 产物路径 / 错误 |

> ⚠️ **差异说明**：需求文档把 `n_geometry_ok` 列为 `verification.csv` 的列——**它其实是
> `verification.json` / `verification.md` 汇总段的字段（值为 `status_geo=='ok'` 的行数）**，
> CSV 中没有这一列。CSV 里对应的是每行的 `status_geo`。

### 2.3 `candidates_typical.csv`（**24 列 / 160 数据行**）

列：`tag, stem, sample, mode, status, sequence, n_peptide, sg_sg_pre_A, sg_sg_post_A,
cb_sg_sg_cb_pre_deg, cb_sg_sg_cb_post_deg, cb_sg_sg_cb_post_abs, disulfide_bonded,
iface_contacts, e_complex_kj, dE_interaction_kj, dE_interaction_kcal, ss_covalent_bond,
cyx_applied, fix_seed, fix_platform, category, rank_key, note`

**`category` 语义与计数（实测）**：

| 类别 | 条数 | 含义 |
|---|---|---|
| `A_best` | 5 | 四指标（Sγ 距离、二面角、接触数、ΔE）综合最优的展示候选 |
| `B_ok` | 144 | 成键合格、几何正常的常规通过项 |
| `C_borderline` | 10 | 贴阈值（如 Sγ 2.47–2.49 Å 接近 2.5 Å 上界），可用但余量小 |
| `D_rejected` | 1 | 被拒（起点撞受体导致 `no_disulfide` 的那条） |
| **合计** | **160** | — |

**`rank_key` 的作用**：1–159 的**全局排名序号（1 = 最优）**，仅对 A/B/C 共 159 条赋值；
它**只按几何一致性（Sγ 距离、二面角贴近理想值）排序，不按能量排序**——跨 stem 的绝对能量不可比
（见 §3 与 `docs/PHASE3_SUMMARY.md` §9）。`D_rejected` 的 `rank_key` 为空串，即被排除在排序之外。
注意 `rank_key` **不是**行号（文件按 `tag` 字典序排列）。
`note` 为逐行中文判定理由（无空值）。

### 2.4 Phase 2 校验表

- `verification_template_*.csv`（25 列）：`tag, mode, pdb_chainA_len, pdb_chainB_len, pdb_len_in_16_25,
  receptor_len_115, ca_1_to_L, ring_closure_ok, ca_3_to_L, disulfide_plausible, trb_exists, contigs_ok,
  contigs, plddt_final_mean, fasta_exists, n_designed, len_min, len_max, n_seq_all_pass, n_seq_failed,
  example_seq, all_seq_pass, fasta_len_matches_pdb, all_passed, failed_checks`
  —— 核心结论字段为 `all_passed`（全部检查通过）。
- `verification_smoke.csv`：同构的冒烟表，`all_passed=True` 即通过。

---

## 3. 三条必读免责口径（防止误用）

### 3.1 `dE_interaction_kj` 不是结合自由能（`docs/ISSUES.md` §28）

```
dE_interaction_kj = E_complex − E_peptide − E_receptor
```

它是**同一构象下的 GB-Neck2 隐式溶剂单点能差**（amber14-all 力场，只做最小化、无构象采样、无熵项）。
**不是** ΔG_bind，**不能**与 Rosetta `dG_separated` 并列比较（不同力场、不同定义、不同参照态）。
仅可在**同一后端、同一批次**内部作相对参考。

### 3.2 `iface_contacts` 不是打分函数

`iface_contacts`（界面重原子接触数）与 `dE_interaction` 的 Pearson 相关系数仅 **r = −0.08**
（`docs/PHASE3_SUMMARY.md` §5 第 3 条）。存在「接触多但 dE 为正（不利）」的硬反例，且全表有 17 条 ok 行
`dE` 为正值。故**接触数只能作描述量，绝不可用于候选排序**。

### 3.3 cyclic 的 `sg_sg_pre` 与 0.9938 成键率来自约束，不是骨架天然几何

全部 160 行 cyclic 的 `sg_sg_pre` 落在 **3.278–14.326 Å（全部 > 2.5 Å）**，即 Phase 2 骨架**并不天然**
把两个 Cys 摆成二硫键几何。`disulfide_bonded` 的 0.9938（159/160）成键率，是由
**SG–SG 谐波距离约束 + 5000 步最小化 + 主链位置约束**「拉」出来的结果。
任何「这些序列本来就二硫键稳定」的解读都是错误的；本流程证明的是「**在当前力场与约束下可以被拉成**二硫键」。

---

## 4. 复现命令

完整流程见 [`docs/RUNBOOK.md`](../docs/RUNBOOK.md)。校验单步（`ROOT` 为仓库根）：

```bash
# 重新生成 cyclic / linear 的独立校验三件套
python "$ROOT/scripts/12_verify_fullatom_outputs.py" \
  --log  "$ROOT/outputs/fullatom_openmm_cyclic/reconstruction_log.csv" \
  --out  "$ROOT/outputs/verification_fullatom_openmm_cyclic"

# 校验整个 release 内容（CHECKSUMS + JSON/CSV 结构 + 关键数字回归）
python "$ROOT/verify_release.py"
```

`verify_release.py` 会对本文档所述关键数字（160 行、159 ok、0.9938、linear 0/160、category 计数等）
做回归断言，防止数据被误替换。
