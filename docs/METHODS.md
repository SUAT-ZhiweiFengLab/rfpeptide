# 方法（Methods）

本文档是 release 包的计算方法说明，可直接作为论文 Methods 章节与补充材料的技术底稿。
所有软件版本、commit、硬件与推理参数均从 [`docs/manifest.json`](manifest.json) 读取，**没有任何一个版本号是推测或手写的**；
凡引用参数均标注来源（脚本:行号 或 manifest 键）。结果数值见 [`docs/RESULTS_TABLES.md`](RESULTS_TABLES.md)，
其全部由 [`docs/_compute_tables.py`](_compute_tables.py) 从 `results/` 原始 CSV 现算。

---

## 1. 靶点与设计目标

我们选择自噬受体蛋白 **GABARAP** 作为结合靶点，目标设计一条**大环（macrocyclic）肽结合剂**。
受体结构取自 PDB 条目 **7zkr** 的 **A 链、残基 3–117**，共 **115 个残基**；
该区段保留了 GABARAP 的完整泛素样折叠与关键结合沟槽（包括与 LIR 基序相互作用的位点）。
所有建模、对接与能量计算都以这份 115 残基的结构为唯一受体定义，链 ID 统一记为 B，新设计的肽链记为 A。

我们把设计目标形式化为一条**头尾环化、且含一对分子内二硫键**的肽：序列格式固定为
`GGC + [N × 20 种标准氨基酸] + C`，其中 `N ∈ [12, 21]`，因此全长 `L = N + 4 ∈ [16, 25]`。
这一格式有两个用意：首尾 Cys 之外再引入一对可形成二硫键的 Cys（位置 3 与位置 L），
使环肽在宏观环化之外还有一层共价钉合（staple），从而在不显著增加链长的前提下提高构象刚性与蛋白酶抗性。
`GGC` 前导同时充当 ProteinMPNN 的残基名模板锚点（见 §3）。

我们刻意**不**指定具体结合表位，而是通过 RFdiffusion 的 hotspot 残基把设计引向 GABARAP 的 α2 螺旋与邻近沟槽，
让扩散模型自行决定肽的走向与二级结构；这样可以避免把先验的构象偏好强加给生成过程。

## 2. 骨架生成（RFdiffusion）

大环肽骨架由 **RFdiffusion**（Watson 等，*Nature* 2023）生成，代码取自
`https://github.com/RosettaCommons/RFdiffusion.git` 的 `rfpeptides` 分支，commit
**`3ecb01f2423e90ed524a70a1bcf02a2a249a64ac`**（`manifest.json → repos.RFdiffusion`）。
运行环境为 `rfpeptides` conda 环境，Python **3.9.23**、torch **2.3.1.post300**（CUDA 12.0，`cuda_available=true`）、
dgl **2.3.0**、e3nn **0.3.3**、`rfdiffusion` **1.1.0**（`manifest.json → conda_env`）。

**基线（Phase 1）** 使用仓库自带的环肽示例配置，contig 为 `[12-18 A3-117/0]`，
即新设计链长 12–18、受体固定为 A 链 3–117，`inference.cyclic=True`、`inference.cyc_chains='a'`、
`diffuser.T=50`、`inference.num_designs=10`
（[`scripts/04_run_baseline.sh:63-69`](../scripts/04_run_baseline.sh)）。
**模板（Phase 2）** 把 contig 改为 `[16-25 A3-117/0]`，长度区间变为 16–25、对应 `N = L − 4 ∈ [12, 21]`，
`inference.num_designs=20`，cyclic 与 linear 两条产线各跑一遍
（数量与 cyclic 参数见 [`scripts/07_run_template_baseline.sh:52-68`](../scripts/07_run_template_baseline.sh)，
contig 与扩散步数见同脚本 `:93`、`:96`）。
两条产线的唯一差别是 `inference.cyclic` 取 `True` / `False`；linear 产线仅用于对照，不作为候选来源。

本工作**没有使用 partial diffusion**。原因不是偏好，而是接口限制：`diffuser.partial_T`
会断言输入 PDB 的残基数等于 contig 隐含的输出长度（`model_runners.py:341-346`），
而 `provide_seq` 使用等长布尔索引（`model_runners.py:375-383`）；
两者都无法处理 `[16-25]` 这种**变长** contig，因此 partial diffusion 与我们的变长设计目标在实现上不相容
（`manifest.json → template_pipeline.why_not_scheme_A`，另见 [`docs/ISSUES.md`](ISSUES.md) §18）。

**checkpoint 选择**：六个 hotspot 残基 `A48, A50, A51, A52, A62, A65`
（[`scripts/04_run_baseline.sh:69`](../scripts/04_run_baseline.sh)）非空且 `scaffoldguided=False`，
按 `model_runners.py:84-86` 的判定逻辑会自动选中 **`Complex_base_ckpt.pt`**（`manifest.json → inference_config`）。
生成 10 条骨架耗时约 0.46–0.5 min/design（`manifest.json → runs[name=baseline]`）。

## 3. 序列设计（ProteinMPNN）

在每条骨架上，我们用 **ProteinMPNN**（Dauparas 等，*Science* 2022）设计序列，代码取自
`https://github.com/dauparas/ProteinMPNN.git` 的 `main` 分支，commit
**`8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`**（`manifest.json → repos.ProteinMPNN`）。
权重为 `soluble_model_weights/v_48_020.pt`，每条骨架采样 **8** 条序列，`sampling_temp = 0.1`，`seed = 37`，
只重设计肽链 A、固定受体链 B
（[`scripts/06_run_proteinmpnn.sh:84-91`](../scripts/06_run_proteinmpnn.sh)；
`manifest.json → runs[name=proteinmpnn]`）。

**大环首尾同一位点**：环肽的第 1 位与第 L 位在化学上是同一个位点，必须共享同一氨基酸身份。
我们用 `--tied_positions_jsonl` 把二者绑定（[`scripts/06_run_proteinmpnn.sh:91`](../scripts/06_run_proteinmpnn.sh)），
并在失败时自动回退到不带 tie 的重试路径。10 条骨架全部 `ring_closure_tied_ok = 10/10`。

**模板法的四个固定位点（Phase 2）**：Phase 2 的骨架是 poly-Gly 模板，因此不能直接让 MPNN 采样 `GGC…C` 框架。
我们采用**方案 B（残基名模板化 + `fixed_positions`）**：先把骨架第 1、2 位残基名改为 `GLY`，
把第 3 位与第 L 位改为 `CYS`，再用 `--fixed_positions_jsonl` 冻结 `chain A [1, 2, 3, L]`，
并用 `--omit_AAs C` 禁止在中间 N 位出现半胱氨酸，确保全序列只有设计的那一对 Cys
（[`scripts/08_run_proteinmpnn_fixed.sh:64-66, 174-180`](../scripts/08_run_proteinmpnn_fixed.sh)；
`manifest.json → template_pipeline.stage2`）。
必须「先改残基名、再 `fixed_positions`」，因为 ProteinMPNN 的 `fixed_positions` 语义是
**只冻结当前残基身份**（`protein_mpnn_utils.py:306-311`）；对全 GLY 骨架直接冻结只会固定住 GLY，永远得不到 `GGC…C`。
Phase 2 每条骨架 8 条序列，20 条骨架产生 **160** 条设计序列
（`manifest.json → template_runs[].sequences_designed`）。

## 4. 全原子重构（OpenMM）

扩散与 MPNN 只在**主链层级**给出结构，且骨架是 poly-Gly，**没有 Sγ 原子**。
Cys3 与 CysL 的侧链根本不存在，因此「二硫键是否形成」无法从主链几何判定。
我们用 **OpenMM 8.6.0.dev** 完成侧链重建与约束最小化，把这一层补上。

**受体侧链嫁接**：受体 B 链的侧链由 `graft_receptor` 从 7zkr 晶体结构**直接嫁接**到设计复合物上，
不重新预测，以免引入侧链预测误差；`graft_mode` 与 `receptor_identity_pct` 逐行记录在 CSV 中
（[`scripts/14_sidechain_reconstruction_openmm.py:558`](../scripts/14_sidechain_reconstruction_openmm.py)）。
**缺失原子补齐**：所有缺失重原子由 PDBFixer 的 `addMissingAtoms` 补齐
（[`scripts/14_sidechain_reconstruction_openmm.py:188`](../scripts/14_sidechain_reconstruction_openmm.py)）。

**Cys → CYX 与真实 SG–SG 共价键**：这一步有三个必须同时满足的条件。
(1) 只把残基改名为 `CYX` 并删掉 SG 上的 HG 是不够的——amber14 力场里**只有 `CCYX` 模板**（两个 Cys 连成胱氨酸的形式），
没有「孤立 CYX」，力场会报 `No template found for residue ... The atoms and bonds in the residue match CCYX,
but the set of externally bonded atoms is missing`
（[`scripts/14_sidechain_reconstruction_openmm.py:255-261`](../scripts/14_sidechain_reconstruction_openmm.py)）。
(2) 因此必须在 Topology 里**加入真正的 SG–SG 共价键**
（[`scripts/14_sidechain_reconstruction_openmm.py:307`](../scripts/14_sidechain_reconstruction_openmm.py)），
使每个 CYX 的 SG 恰好有 1 个外部 S 邻居，模板匹配才成立。
(3) 若不建键而只靠非键相互作用与谐波约束，SG–SG 会被 LJ 排斥推开，二硫键永远建不起来
（[`docs/ISSUES.md`](ISSUES.md) §26）。

**能量函数**：`amber14-all.xml` + `implicit/gbn2.xml`，`NoCutoff`
（[`scripts/14_sidechain_reconstruction_openmm.py:381, 524`](../scripts/14_sidechain_reconstruction_openmm.py)；
`manifest.json → phase3_fullatom.forcefield`）。除标准项外叠加三个自定义项：

* **SG–SG 谐波约束** `U = 0.5·k_ss·(r − r₀)²`，`k_ss = 1.0e5 kJ/mol/nm²`，`r₀ = 2.03 Å`
  （`SS_SG_SG_IDEAL = 2.03`，[`scripts/fullatom_common.py:44`](../scripts/fullatom_common.py)；
  力表达式 [`scripts/14_sidechain_reconstruction_openmm.py:407-409`](../scripts/14_sidechain_reconstruction_openmm.py)）。
* **CB–Sγ–Sγ–CB 二面角约束** `U = 0.5·k_tor·(1 − cos(2(θ − θ₀)))`，
  `k_tor = 5000 kJ/mol`、`θ₀ = 90°`（`SS_DIHEDRAL_IDEAL = 90.0`，[`scripts/fullatom_common.py:46`](../scripts/fullatom_common.py)；
  力表达式 [`scripts/14_sidechain_reconstruction_openmm.py:429-432`](../scripts/14_sidechain_reconstruction_openmm.py)）。
  该式对 θ₀ ± 180° 与 θ₀ 等价，因此同时允许 ±90° 两种手性，符合二硫键的物理事实。
* **主链位置约束** `U = 0.5·k_bb·((x−x₀)² + (y−y₀)² + (z−z₀)²)`，`k_bb = 1.0e5`
  （[`scripts/14_sidechain_reconstruction_openmm.py:451`](../scripts/14_sidechain_reconstruction_openmm.py)）。
  只作用于主链重原子，使侧链重建不破坏扩散得到的主链构象。

**最小化**：`LocalEnergyMinimizer.minimize(context, tol=10.0 kJ/mol/nm, maxIter=5000)`
（`--min-iters 5000`、`--tol 10.0`，[`scripts/14_sidechain_reconstruction_openmm.py:799-801`](../scripts/14_sidechain_reconstruction_openmm.py)）。

**确定性**：见 §7。这是本流程最容易被忽略、后果最严重的一环。

**产物**：每条记录输出一个 PDB 与一行 `reconstruction_log.csv`（**59 列**），
逐行记录 `sg_sg_pre` / `dih_pre` / `sg_sg_post` / `cb_sg_sg_cb_post`、
`e_complex_kj` / `e_peptide_kj` / `e_receptor_kj` / `dE_interaction_kj`、
以及 `fix_seed` / `fix_platform` / `n_atoms_system` / `n_forces_system` / `wall_sec` / `error` 等审计字段。
CYX 残基在 PDB 中以 **HETATM** 写出（OpenMM 对非标准残基的默认行为，见
[`scripts/14_sidechain_reconstruction_openmm.py:694`](../scripts/14_sidechain_reconstruction_openmm.py) 附近注释）。

## 5. 界面能量

界面相互作用能用**单点能量差**定义：

```
dE_interaction = E_complex − E_peptide − E_receptor
```

三项都在**同一套力场**（`amber14-all + implicit/gbn2`，`NoCutoff`）下、对**同一个已最小化构象**求值；
`E_complex` 是肽 + 受体复合物、`E_peptide` 是单独取出的肽、`E_receptor` 是单独取出的受体。
由于三项共享体系参数、平台与构象，差值只反映**肽与受体之间的非键相互作用**（范德华 + 静电 + GB 溶剂化项之差）。
147 kJ/mol ≈ 35 kcal/mol 量级的数值符合「一个中等偏好的蛋白–肽界面」的直觉。

**必须明确：`dE_interaction` 不是结合自由能 ΔG_bind。** 它不包含：
(1) 构象熵损失；(2) 溶剂/离子重排的显式处理（GB-Neck2 是隐式近似）；
(3) 结合诱导的构象弛豫（我们只做单点，不做复合物与单体的分别最小化）；
(4) 质子化态与 pH 效应。把它当作 ΔG_bind 会系统性高估亲和力。
详见 [`docs/ISSUES.md`](ISSUES.md) §28 与本文 §7 局限③。

`iface_contacts`（界面接触数）由独立的校验脚本按 4.0 Å 重原子距离判据统计，
它是**描述量而非打分**：实测其与 `dE_interaction` 的 Pearson r 在 ok 组为 **−0.0798**
（全量 −0.031，linear 对照 +0.2772），且存在 17 条 ok 行的 dE 为正值。
因此我们从未用接触数做候选排序。数值见 [`docs/RESULTS_TABLES.md`](RESULTS_TABLES.md) 表 3。

## 6. 验证闸门与判定

我们在流程中设置四道闸门，全部在运行前定义、运行后逐条核对，不做事后挑选。判据原文见
[`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §4。

| 闸门 | 判据 | 本轮实测结论 |
|---|---|---|
| **G1′** 环境可用 | OpenMM 可 `import`，至少一个平台能建 Context，平台名入日志 | OpenMM `8.6.0.dev-c6173db` / Python `3.10.22` / numpy `2.2.6`；`platforms_loadable = [OpenCL, CPU, Reference]`，CUDA 因 `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)` 不可用；320 行记录 `openmm_platform` 全为 `OpenCL` → **通过** |
| **G4** 子集先验 | Phase 2 判 `disulfide_plausible` 的 8 个 tag 在 Phase 3 中成键 ≥ 6/8 | Phase 2 的 8 个 tag（`cyclic_0/4/8/13/14/15/16/19`）在 Phase 3 中 **64/64 行成键**，每个 tag 8/8 → **通过** |
| **G5** linear 分离度 | linear 不应形成二硫键 | linear **0/160 成键**，Sγ–Sγ 终点 17.532–36.013 Å（中位 26.130）；cyclic 全量中位 2.133 Å，分离度 **12.25×** → **PASS** |
| **G6** 无静默失败 | `error` 非空行数 = 0 | 320 行 `error` 全空；`status` = ok 319 + no_disulfide 1（该 1 条为物理结论）→ **通过** |

**G4 的意义**：Phase 2 只用 Cα 代理量（`CA3–CAL ≤ 6.5 Å`）给出 8/20 个 `disulfide_plausible=True`。
G4 检验的是这个**廉价先验是否真的预测了成键**。结果 64/64 全部成键，说明 Cα 代理量在本体系里是可靠的筛子；
但这并不等于「Cα 代理量在所有体系都可靠」，它只在几何近似成立时有效。

**G5 的意义**：linear 对照产线不加 CYX、不建 SG–SG 键。若 linear 也能成键，说明成键来自力场伪影而非环化几何。
实测 0/160 成键、Sγ–Sγ 中位 26.130 Å，干净地排除了这一可能。

**G6 的意义**：`status = no_disulfide` 的那一行（`cyclic_7` s1）**不是**流程失败。
它的起点就撞入受体（`min_iface_dist = 1.772 Å`），最小化零步返回，这是**正确的物理否决**。
G6 判的是「`error` 列是否为空」，也就是「有没有异常被吞掉」；这一行 `error` 为空，
说明流程如实记录了物理结论而非崩溃。详见 [`docs/RESULTS_TABLES.md`](RESULTS_TABLES.md) 表 6a。

最终候选按两套独立排序呈现（`rank_key` 与 `category`）：
`category` 的 **A_best** 要求 `|Sγ–Sγ − 2.03| ≤ 0.05`、`|二面角 − 90| ≤ 0.6°`、`iface_contacts ≥ 70`、`dE_kcal ≤ −20`；
**C_borderline** 为 `Sγ–Sγ ≥ 2.472 Å`；**D_rejected** 为所有 `status ≠ ok`；其余为 **B_ok**。
实算分布为 **5 / 144 / 10 / 1**（[`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §12.1）。

## 7. 可复现性声明

**硬件**（`manifest.json → hardware`）：Ubuntu 24.04.4 LTS（kernel 6.14.0-27-generic）、
NVIDIA **RTX 5880 Ada Generation**（49140 MiB、compute capability **8.9 / sm_89**）、
驱动 580.173.02、系统 nvcc CUDA 12.0（V12.0.140）、48 CPU 核心、251 GiB RAM。

**软件与版本**：
* `rfpeptides` 环境 —— Python **3.9.23**，torch **2.3.1.post300**（CUDA 12.0），dgl **2.3.0**，numpy **1.26.4**，e3nn **0.3.3**，`rfdiffusion` **1.1.0**。
* `rfpeptides_pyrosetta` 环境 —— Python **3.10.22**，**OpenMM 8.6.0.dev-c6173db**，numpy **2.2.6**，PDBFixer（OpenMM 发行版自带）。
* RFdiffusion commit `3ecb01f2…`，ProteinMPNN commit `8907e667…`（完整哈希见 §2、§3）。

**随机种子与确定性**：RFdiffusion 与 ProteinMPNN 分别固定 `seed = 37`；全原子重构固定
`--fix-seed 20241127` 与 `--fix-platform Reference`。后者不是可选优化，而是必需项：
PDBFixer 的 `addMissingAtoms` 有**两个独立随机源**——
(1) `LangevinIntegrator` 的种子（`pdbfixer.py:1281-1283`；当新原子间距 < 1.3 Å 时还会跑 10×200 步 Langevin 抖动，
`pdbfixer.py:1308-1310`），
(2) `mm.Context(system, integrator)` **未指定平台**（`pdbfixer.py:1284-1287`），落到 OpenCL 后浮点归约顺序不定。
实测证据（[`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §8.3）：

| 配置 | Sγ–Sγ 起点三次重复 (Å) | spread |
|---|---|---|
| 默认 OpenCL（未固定种子） | 5.1421 / 5.1767 / 5.1622 | **0.0346** |
| **Reference + `--fix-seed 20241127`** | **6.840038 × 3** | **0.000000** |
| Reference + `seed=None` | 6.767 / 9.497 | **2.730** |

只锁平台不锁种子时 spread 达 2.730 Å（足以让「成键 / 不成键」翻转）；两者同时锁才逐位一致。
生产运行因此采用「PDBFixer 用 Reference 平台保证确定性 + 最小化用 OpenCL 保证速度」的混合配置，
CSV 中 320 行的 `fix_seed` 与 `fix_platform` 均为单一取值，可逐行审计。

**规模与分片**：全量运行使用 `--samples all --shards 16`。
分片不是性能优化，而是**规避显存/上下文限制的必需手段**：单进程处理 160 条会在
`clCreateContext` 处失败（`clCreateContext (-6)` / `CL_OUT_OF_HOST_MEMORY`，见 [`docs/ISSUES.md`](ISSUES.md) §32）。
`--shards 16` 把批次切成 16 个独立短进程串行执行，每片结束释放上下文。
本轮实际耗时 cyclic 约 19 min、linear 约 12 min（[`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §10.1）。

**完整性校验**：release 包内所有文件的 sha256 记录在 [`CHECKSUMS.txt`](../CHECKSUMS.txt)，
可由 `python3 verify_release.py` 一键复验（校验清单完整性、JSON/JSONL 可解析性、CSV 列一致性、关键回归断言）。
`results/checksums/SOURCE_MTIMES.txt` 另记录了 110 个源文件的 sha256 与 mtime，用于追溯上游状态。

---

## 参数总表

> 来源列的「脚本:行号」指向本 release 的 `scripts/`；`manifest:xxx` 指向 [`docs/manifest.json`](manifest.json) 的键路径。

| 参数 | 值 | 说明 | 来源 |
|---|---|---|---|
| 靶点 PDB / 链 / 残基 | `7zkr` / A / 3–117 | 115 残基受体 | `manifest:inference_config.input_pdb` |
| 肽序列格式 | `GGC + [N×20AA] + C` | `N ∈ [12,21]`，全长 16–25 | `manifest:template_pipeline.goal_sequence_format` |
| 大环化 | `inference.cyclic=True`，`cyc_chains='a'` | 头尾肽键闭合 | `scripts/04_run_baseline.sh:66,68` |
| baseline contig | `[12-18 A3-117/0]` | Phase 1 | `scripts/04_run_baseline.sh:64` |
| template contig | `[16-25 A3-117/0]` | Phase 2，变长 | `scripts/07_run_template_baseline.sh:93` |
| 扩散步数 | `diffuser.T=50` | 两条产线一致，保证可比 | `scripts/04_run_baseline.sh:67`；`scripts/07_run_template_baseline.sh:96` |
| hotspot 残基 | `A48 A50 A51 A52 A62 A65` | 触发 Complex_base_ckpt | `scripts/04_run_baseline.sh:69` |
| checkpoint | `Complex_base_ckpt.pt` | 由 hotspot 非空自动选中 | `manifest:inference_config.checkpoint_selected` |
| 骨架设计数（Phase 1） | 10 | smoke=1 | `scripts/04_run_baseline.sh:38` |
| 骨架设计数（Phase 2） | 20 / 模式 | smoke=1 | `scripts/07_run_template_baseline.sh:53` |
| ProteinMPNN 权重 | `v_48_020` | soluble model | `scripts/06_run_proteinmpnn.sh:86` |
| 每条骨架序列数 | 8 | Phase 1 与 Phase 2 一致 | `scripts/06_run_proteinmpnn.sh:31`；`08:64` |
| MPNN 采样温度 | 0.1 | 低温 | `scripts/06_run_proteinmpnn.sh:32`；`08:65` |
| MPNN 种子 | 37 | 固定 | `scripts/06_run_proteinmpnn.sh:90`；`scripts/08_run_proteinmpnn_fixed.sh:66` |
| 环化 tie | `--tied_positions_jsonl` | 第 1 位 ≡ 第 L 位 | `scripts/06_run_proteinmpnn.sh:91` |
| 模板化残基名 | pos1,2→GLY；pos3,L→CYS | 方案 B 第一步 | `scripts/08_run_proteinmpnn_fixed.sh:117` 起；`manifest:template_pipeline.stage2.templating` |
| 固定位点 | `chain A [1,2,3,L]` | 方案 B 第二步 | `scripts/08_run_proteinmpnn_fixed.sh:179` |
| 排除氨基酸 | `C`（仅中间位） | 保证只有设计的那一对 Cys | `scripts/08_run_proteinmpnn_fixed.sh:180` |
| 力场 | `amber14-all.xml` + `implicit/gbn2.xml`，`NoCutoff` | 受体与肽共用 | `scripts/14_sidechain_reconstruction_openmm.py:381,524` |
| OpenMM 版本 | 8.6.0.dev（c6173db） | 平台 OpenCL 最小化 | `manifest:phase3_fullatom.openmm_version`；`environment/openmm-info.txt` |
| Cys 残基名 | `CYS → CYX` | amber14 只有 CCYX 模板 | `scripts/14_sidechain_reconstruction_openmm.py:275` |
| SG–SG 共价键 | `topology.addBond(sg1, sg2)` | 模板匹配必需 | `scripts/14_sidechain_reconstruction_openmm.py:307` |
| Sγ–Sγ 理想距离 | 2.03 Å | 谐波约束目标 | `scripts/fullatom_common.py:44` |
| 二面角理想值 | 90°（允许 ±） | `1−cos(2(θ−θ₀))` 形式 | `scripts/fullatom_common.py:46` |
| `k_ss` | 1.0e5 kJ/mol/nm² | SG–SG 谐波力常数 | `scripts/14_sidechain_reconstruction_openmm.py:773` |
| `k_tor` | 5000 kJ/mol | 二面角力常数（旧版 1000 已修正） | `scripts/14_sidechain_reconstruction_openmm.py:785` |
| `k_bb` | 1.0e5 | 主链位置约束 | `scripts/14_sidechain_reconstruction_openmm.py:789` |
| 最小化步数上限 | 5000 | `LocalEnergyMinimizer` | `scripts/14_sidechain_reconstruction_openmm.py:799` |
| 最小化容差 | 10.0 kJ/mol/nm | `--tol` | `scripts/14_sidechain_reconstruction_openmm.py:801` |
| 最小化积分器 | `VerletIntegrator(0.001)` | 仅用于建 Context | `scripts/14_sidechain_reconstruction_openmm.py:527` |
| PDBFixer 种子 | 20241127 | 确定性的必要条件之一 | `scripts/14_sidechain_reconstruction_openmm.py:791` |
| PDBFixer 平台 | `Reference` | 确定性的必要条件之二 | `scripts/14_sidechain_reconstruction_openmm.py:167,794` |
| 成键判定阈值 | 2.5 Å | `SS_SG_SG_MAX` | `scripts/12_verify_fullatom_outputs.py:42` |
| 二面角合格区间 | \|60–120\|° | `SS_DIHEDRAL_ABS_MIN/MAX` | `scripts/12_verify_fullatom_outputs.py:43-44` |
| 界面接触判据 | 4.0 Å（重原子） | 描述量，非打分 | `scripts/12_verify_fullatom_outputs.py:45`（`CLASH_CUTOFF` 2.0 见 `:46`） |
| 分片数 | 16 | 规避 `clCreateContext (-6)` | `manifest:phase3_fullatom`；`ISSUES §32` |
| 样本范围 | `--samples all` | 20 骨架 × 8 | `scripts/13_run_fullatom_pipeline.sh:76,93`（脚本默认空，由 `run_all.sh` 显式传入） |
| 后端 | `openmm` | Rosetta 无许可证，未跑 | `manifest:phase3_fullatom.backend_primary` |

参数表共 **38 行**，覆盖 4 个层面：**靶点与设计定义**（6 项）、**扩散与序列设计**（12 项）、
**全原子力场与约束**（14 项）、**判定阈值与运行策略**（6 项）。

---

## 局限（Limitations of the computational protocol）

以下七条是**本方法本身的边界**，不是实现缺陷；其中若干条已写入 [`docs/ISSUES.md`](ISSUES.md)，此处集中声明以便审稿人一次看全。

1. **侧链是非旋转异构体构象（non-rotamer）。** 侧链由 PDBFixer 补齐后经 `LocalEnergyMinimizer` 松弛，
   并未做离散旋转异构体搜索（无 Rosetta `packer`、无 SCWRL）。
   因此侧链构象的**相对布居**不具物理意义，不能用于讨论具体氢键网络或堆积细节；只能用于判断「在给定主链下能否形成合理界面」。
   （[`docs/ISSUES.md`](ISSUES.md) §29）

2. **`dE_interaction ≠ ΔG_bind`。** 见 §5。它是单点能量差，不含构象熵、溶剂重排、结合诱导弛豫与质子化效应。
   用它给候选排序是**相对筛选**，任何绝对亲和力（Kd、ΔG）的推断都超出本方法能力范围。
   相同序列落入不同局部极小（rank 37 与 rank 53，dE 差 21.8 kJ/mol）本身就是它不能当绝对能量的直接证据。
   （[`docs/ISSUES.md`](ISSUES.md) §28）

3. **没有显式溶剂，也没有膜环境。** 全流程用 `implicit/gbn2`（GB-Neck2）隐式溶剂与 `NoCutoff`。
   GABARAP 是胞质可溶蛋白，隐式溶剂尚可接受；但 GB-Neck2 对**界面水分子的桥接作用**与**离子效应**刻画不足，
   而这两者在蛋白–肽界面常常贡献显著。若靶点换作膜蛋白或界面高度溶剂化的体系，此近似会明显失效。

4. **没有分子动力学弛豫。** 我们只做能量最小化（5000 步上限），**没有跑 MD**。
   因此无法评估构象稳定性、无法给出 RMSF / 二级结构保持率、也无法判断该界面在 300 K 下是否维持。
   「最小化后几何合格」与「室温下稳定」是两件不同的事，本工作只证明了前者。

5. **只针对单一靶点 GABARAP。** 全部结论（包括 G4 的 64/64、0.9938 的成键率）都来自 GABARAP 一个体系、20 条骨架、160 条设计。
   换靶点后，Cα 代理量 `CA3–CAL ≤ 6.5 Å` 的可靠性、`k_tor = 5000` 是否合适、乃至成键率本身，都需要重新验证。
   本工作**不声称**这套参数可迁移。

6. **Rosetta 交叉验证未运行。** 原计划用 PyRosetta（`ref2015`）对同一批构象做独立打分以交叉验证 OpenMM 结果，
   但本环境无 PyRosetta 学术许可证（`manifest.json → phase3_fullatom.backend_pending` = 「rosetta（无学术凭据）」），
   故 **未执行**。这意味着 `dE_interaction` 目前只有 OpenMM 一个力场来源，没有第二套力场的一致性检验。
   需要特别注意：**OpenMM 的 kJ/mol 与 Rosetta 的 REU 不可直接比较**，即使将来补跑也只能做秩相关而非数值等价。

7. **0.9938 的成键率是约束产生的，不是骨架的固有性质。** 这是最容易被误读的一条。
   160 条设计的 Sγ–Sγ **起点全部 > 2.5 Å**（最小 3.278 Å，中位 9.004 Å），说明 Phase 2 骨架**并不天然**把两个 Cys 摆成二硫键几何。
   0.9938 是「SG–SG 谐波约束（k=1e5）+ CB–Sγ–Sγ–CB 二面角约束（k=5000）+ 主链位置约束 + 5000 步最小化」**拉**出来的结果。
   正确表述是「在当前力场与约束下**可以被拉成**二硫键」，而非「这些序列本来是二硫键稳定的」。
   同理，post 二面角 159/159 收敛到 87–92° 是 `k_tor` 的强制力所致，**post 二面角几乎没有区分度，不能用于候选排序**。
   （[`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §5.1 第 1、2 条）

**额外需要向读者说明的三点**（不属于上述七条局限，但会影响数字引用）：

* `iface_contacts` 与 `dE` 的中位数在 **ok 子集（159）** 与 **全量（160）** 下不同（55.0 vs 54.5、−23.42 vs −23.40）。
  引用时必须写明口径，详见 [`docs/RESULTS_TABLES.md`](RESULTS_TABLES.md) 附录。
* `dih_pre` 的「66/160 落在 60–120°」**只在取绝对值时成立**；带符号口径只有 35/160。
* Phase 1 的「10」是**骨架数**；设计序列总数是 **80**（10 × 8），引用时不要混用。
