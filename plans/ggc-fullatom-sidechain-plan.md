# Phase 3 架构计划：GGC+N+C 模板环肽的侧链重建与全原子验证

## 0. 决策前提（已由用户确认）

- 工具：**PyRosetta**，评分体系沿用 Rosetta（`ref2015`，含 `dslf_fa13` 二硫键项）。
- 目标：① Cys3–CysL 二硫键在 **Sγ–Sγ 原子级**确认；② 肽–受体界面能量评估；③ 高质量候选筛选。
- 优先级：`disulfide_plausible=True` 的 8/20 骨架子集（tag 0, 4, 8, 13, 14, 15, 16, 19）先跑通，再全量。

---

## 1. 现场核实结论（决定了方案必须怎么写）

以下均为读源码/读产物得出，非推测。

### 1.1 输入契约

| 项 | 实际情况 |
|---|---|
| 骨架 | `outputs/templated_{mode}/diffused_ggc_{mode}_{i}.pdb`（**文件名不含 mode 前缀**） |
| 模板化骨架 | `outputs/templated_stage2/{mode}_diffused_ggc_{mode}_{i}.pdb`（已把 1/2 位改 GLY、3/L 位改 CYS） |
| FASTA | `outputs/mpnn_fixed/{tag}/seqs/{tag}.fa`，其中 `tag = {mode}_{stem}`，`stem = diffused_ggc_{mode}_{i}` |
| 规格 | `outputs/mpnn_fixed_specs/{tag}.jsonl`，内容形如 `{"{tag}": {"A": [1, 2, 3, 19]}}` |
| FASTA 记录数 | **9 条**：第 1 条是 MPNN 附带的 native（header 无 `T=`，序列是 `GGCGGGG…C`），第 2–9 条才是 8 条设计 |
| 产物规模 | 每 mode 20 骨架 × 8 设计 = **160 个复合物**，两 mode 共 320 |

### 1.2 你的示例脚本的 5 处缺陷（必须修正，不能照抄）

1. **`parse_fasta` 取第一条记录** → 拿到的是 native 全 Gly 序列，测出来的永远是 GLY，整个重建等于没做。必须按脚本 09 的规则过滤 `"T=" in header`。
2. **路径写成 `outputs/mpnn_fixed/{name}/seqs/{name}.fa`** → 真实路径带 mode 前缀（`{mode}_{name}`），会全部 FileNotFound。
3. **只 `PackRotamersMover` 不做主链最小化** → 骨架是 poly-Gly，CB 由 N/CA/C 几何推导出来，侧链密度一上来 `fa_rep` 会爆，分数无意义。必须 `FastRelax` + `MoveMap`（主链强约束、侧链放开）。
4. **没有二硫键约束** → Cys3/CysL 各转各的 rotamer，`Sγ–Sγ` 大概率十几 Å，8/20 子集会被误判为"失败"，等于把结论做反。
5. **按 20 个 PDB 循环** → 忽略每骨架 8 条设计，实际要跑 160 个。

### 1.3 新发现的第三个硬事实：**受体也没有侧链**

`templated_cyclic/diffused_ggc_cyclic_0.pdb` 第 300–339 行显示链 B（GABARAP，115 残基）同样**只有 N/CA/C/O**。
→ 只重建肽链，界面能量根本无从计算。必须同时恢复受体侧链。

好消息：`repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb` 是 **2629 行全原子晶体结构**（含 ANISOU、A/B altloc、配体 LE1，链 A = 残基 3–117 共 115 残基），可以直接**移植**受体侧链，不必从头重建。

### 1.4 编号不对齐 → 必须按序列比对

- 晶体链 A：残基 3–117。
- 输出链 B：115 残基，编号约 20–134。
- 两者**不是简单偏移**（晶体 A82=VAL 对应输出 B 的某个 VAL，但 A85/A86 与输出的 B82/B83 中间夹着 83/84 的差异）。
→ 用残基序号搬运侧链会整体错位，必须走**序列比对**建立映射。

### 1.5 环境

`env/pip-freeze.txt`：**无 pyrosetta / openmm / pdbfixer / simtk**；Python 3.9，numpy 1.26.4。
→ PyRosetta 是第一个实施闸门。

---

## 2. 总体架构

```mermaid
graph TD
    A[骨架 PDB templated mode] --> B[解析链A肽与链B受体]
    C[晶体 7zkr 链A 全原子] --> D[序列比对 建立残基映射]
    B --> D
    D --> E[Kabsch 叠加 晶体链A 到 输出链B 主链]
    E --> F[侧链原子随同一刚体变换搬运]
    F --> G[受体侧链恢复完成 局部 repack]
    H[FASTA 过滤 T 记录 取第N条设计] --> I[肽链按设计序列 MutateResidue]
    G --> I
    I --> J[补建 CB 与侧链 rotamer]
    J --> K[加二硫键 SG-SG 距离与二面角约束]
    K --> L[FastRelax 主链受限 侧链放开]
    L --> M[InterfaceAnalyzerMover 界面打分]
    M --> N[输出 fullatom mode tag sN.pdb]
    N --> O[脚本12 几何校验与报告]
    M --> O
```

### 2.1 为什么移植受体而不是重建受体

- 受体是**模板**，其真实 rotamer 就在晶体里，移植保真度高于 de novo repack。
- 一个刚体变换即可完成（RFdiffusion 对 motif 只做整体变换），代价最低。
- **门控**：叠加后主链 RMSD 若 ≤ 1.0 Å → 直接移植 + 界面壳层 repack；若 > 1.0 Å → 记录并退化为全受体 repack（该骨架标记 `graft_degraded`）。

### 2.2 环境隔离（关键工程决定）

**不改动已验证的 `rfpeptides` 环境**。新建独立 conda env：

- 名称：`rfpeptides_pyrosetta`，Python **3.10**（PyRosetta 新版 wheel 对 3.9 支持不稳）。
- 两个环境**只通过 PDB 文件通信**，不做 python 级耦合。
- 好处：PyRosetta 安装失败或版本冲突时，Phase 1/2 的 320 条序列成果零风险。

### 2.3 二硫键的三层处理

1. **约束层**：对 Cys3:SG 与 CysL:SG 加 `AtomPairConstraint`（谐波，2.05 ± 0.05 Å，sd 0.05）；
   再加两条 `DihedralConstraint`（CB–SG–SG–CB ≈ ±90°，sd 5°）以锁定构象手性。
2. **弛豫层**：`FastRelax`（`ref2015`，`ex1/ex2`），主链 Cα 坐标约束 0.5，侧链自由。
3. **成键层**：relax 后尝试 `rosetta.core.conformation.forms_disulfide` 正式拓扑化；
   成功 → `dslf_fa13` 项参与打分；失败 → **不隐藏**，如实写 `disulfide_topology=coordinate_only`。

> linear 模式为对照，**默认不加约束**（Phase 2 已测 0/20 的 Cα 代理不达标，强行约束等于伪造结果）。提供 `--force-disulfide` 仅供诊断。

---

## 3. 文件与职责

| 文件 | 职责 |
|---|---|
| `scripts/10_setup_pyrosetta.sh` | 建 env、`pyrosetta-installer` 安装、许可证/凭据校验、`init()` + `pose_from_pdb` 冒烟、写 `env/pyrosetta-info.txt` |
| `scripts/11_sidechain_reconstruction.py` | 主重建器：输入解析 → 受体移植 → 肽链建侧链 → 二硫键约束 → FastRelax → 界面打分 → 输出 PDB + `reconstruction_log.csv` |
| `scripts/12_verify_fullatom_outputs.py` | 独立几何校验（纯 python 解析 PDB，不依赖 pyrosetta）+ 合并打分 CSV → `verification_fullatom_{mode}.csv/json/md` |
| `scripts/13_run_fullatom_pipeline.sh` | 驱动：先 8/20 子集冒烟，再 cyclic 全量、linear 对照；日志按批次落盘 |

产物目录（**不触碰** Phase 2 任何文件）：

```
outputs/fullatom_cyclic/fullatom_cyclic_diffused_ggc_cyclic_{i}_s{N}.pdb
outputs/fullatom_linear/fullatom_linear_diffused_ggc_linear_{i}_s{N}.pdb
outputs/fullatom_cyclic/reconstruction_log.csv
outputs/verification_fullatom_cyclic.{csv,json,md}
outputs/verification_fullatom_linear.{csv,json,md}
outputs/scores_fullatom_{mode}.csv
```

命名规则：`tag = {mode}_{stem}`，`stem = diffused_ggc_{mode}_{i}`（与脚本 08/09 完全一致，便于下游 join）。

---

## 4. 脚本 11 的实现要点

### 4.1 输入解析（修正缺陷 1、2、5）

```python
# 伪代码
stem = os.path.splitext(os.path.basename(pdb_path))[0]
tag  = f"{mode}_{stem}"
fa   = f"outputs/mpnn_fixed/{tag}/seqs/{tag}.fa"
designs = [(h, s) for h, s in parse_fasta(fa) if "T=" in h]   # 关键：过滤 native
seq = designs[sample_idx - 1][1]
assert len(seq) == len(chain_a_residues)                       # 长度一致性硬校验
```

- `--sample {all|1..8}`，默认 `all`。
- 骨架坐标统一取 `outputs/templated_{mode}/`；残基身份**整体按 FASTA 覆盖**（不依赖 stage2 的改名，避免两套真相）。

### 4.2 受体侧链移植（缺陷 3 的前置）

1. 从 7zkr 取链 A 全原子，按 `(resseq, icode)` 建表；altloc 只保留空或 `A`。
2. 用 `parasail`/纯 python 的 Needleman–Wunsch（或 Rosetta `AlignChainMover`）对**晶体链 A 序列 vs 输出链 B 序列**做全局比对，得到 `crystal_idx -> output_idx`。
3. 取映射上的 CA 原子做 **Kabsch**（需 ≥ 3 对，实际 ~115 对），得 `R, t`。
4. 把晶体该残基的侧链原子（CB 起，含 SG）用 `x' = R x + t` 搬到输出坐标；氢原子丢弃。
5. 计算主链（N/CA/C/O）RMSD 写入日志；> 1.0 Å 则本次走全受体 repack 分支。
6. 只对**界面壳层**（距肽重原子 < 8 Å）做 `RepackMover`，非界面侧链保持晶体构象 —— 既保真又省算力。

### 4.3 肽链建侧链（缺陷 3）

1. `MutateResidue` 逐位改到设计身份（1/2=GLY，3=CYS，L=CYS，中间来自 FASTA）。
2. 缺失 CB 由 Rosetta 依 N/CA/C 几何补建；随后 `PackRotamersMover`（仅肽链，`ex1/ex2`）。
3. 全复合物 `FastRelax`：`MoveMap`
   - 肽链主链：`set_bb(false)` 但加 `AddCoordinateConstraint`（CA, sd 0.5）
   - 受体主链：`set_bb(false)` 且加约束（sd 0.3）
   - 全部侧链：`set_chi(true)`

### 4.4 二硫键与打分（缺陷 4）

- 约束装配见 2.3。
- `InterfaceAnalyzerMover`：`set_interface("A_B")`、`set_pack_interface(True)`（separated 状态单独 repack），
  取 `dSASA`, `dG_separated`, `dG_cross`, `hbonds_int`, `nres_int`。
- 同时记录 `total_score`, `fa_rep`, `dslf_fa13`。
- 失败隔离：单个 design 抛异常 → 记 `status=error:<msg>`，不中断整批（`--continue-on-error` 默认开）。

---

## 5. 脚本 12 的校验列（**新增列，不覆盖 Phase 2**）

纯 python 半径/角度计算，与脚本 09 的 `disulfide_plausible`（Cα 代理）**并列存在**，按 `tag` + `sample` join。

| 列 | 判据 / 含义 |
|---|---|
| `seq_match` | 输出 PDB 肽链序列 == FASTA 设计序列 |
| `receptor_rmsd` | 移植时主链 RMSD |
| `sg_sg_dist` | **核心指标**：Cys3:SG – CysL:SG；≤ 2.5 Å 视为成键 |
| `cb_sg_sg_cb` | 二面角；合理区间 ±60°~±120° |
| `disulfide_bonded` | `sg_sg_dist ≤ 2.5` 且二面角合理 |
| `n_ion_pairs` | 全结构 SG–SG < 2.5 Å 对计数（查是否误配其他 Cys） |
| `iface_contacts` | 肽–受体重原子 < 4.0 Å 接触对 |
| `min_iface_dist` | 界面最近距离（查穿插） |
| `dG_separated` / `dSASA` / `hbonds_int` / `nres_int` | 来自 11 的打分 CSV |
| `total_score` / `fa_rep` / `dslf_fa13` | 同上 |
| `status` | `ok` / `graft_degraded` / `coordinate_only` / `error:*` |

报告头部写清：Phase 2 的 `disulfide_plausible` 是 Cα 代理（阈值 6.5 Å），Phase 3 的 `disulfide_bonded` 是 Sγ 实测，两套指标**不可互换**。

---

## 6. 验收闸门

| 闸门 | 内容 | 通过条件 |
|---|---|---|
| G1 | PyRosetta 环境 | `pyrosetta.init()` 打印版本；`pose_from_pdb` 能读 7zkr 链 A；`ref2015` 打分可用 |
| G2 | 受体叠加质量 | 主链 RMSD 中位数 < 0.5 Å（上限 1.0 Å） |
| G3 | 冒烟 | 单骨架单设计（`cyclic_0`, `s1`）出 PDB，肽链序列与 FASTA 一致，无 `fa_rep` 爆炸 |
| G4 | 子集一致性 | 8/20 子集中 `disulfide_bonded` 的比例 ≥ 6/8（若显著更低，说明 Cα 代理不可靠，如实记录并写进 ISSUES） |
| G5 | 对照分离度 | linear 的 `sg_sg_dist` 中位数明显大于 cyclic |
| G6 | 无静默失败 | 每个 design 都有 `status`，`error:*` 数量与日志一一对应 |

---

## 7. 决策点与默认选择

| # | 决策 | 默认选择 | 理由 |
|---|---|---|---|
| D1 | 受体侧链来源 | 晶体移植 + 界面壳层 repack | 保真度最高、算力最低 |
| D2 | 环境 | 独立 `rfpeptides_pyrosetta` py3.10，文件级解耦 | 不污染已验证环境 |
| D3 | 肽链身份来源 | FASTA 整体覆盖 | 单一真相，不依赖 stage2 改名 |
| D4 | 二硫键强制 | 仅 cyclic 加约束；linear 默认不加 | 避免伪造对照结论 |
| D5 | 跑量 | 先 8/20 子集（8 骨架 × 8 设计 = 64），再 cyclic 全量 160 + linear 160 | 风险前置 |
| D6 | 打分权重 | `ref2015`（自带 `dslf_fa13`） | 与 Rosetta 生态兼容 |

---

## 8. 已知限制（将写入 docs/ISSUES.md 第 21+ 节）

1. 骨架来自 RFdiffusion 的**无侧链**输出，肽链 CB 是几何推导的，不是实验观测。
2. 受体侧链移植依赖晶体构象；若 RFdiffusion 输出对该 motif 有非刚体形变，RMSD 门控会退化到 repack 分支。
3. `FastRelax` 为能量最小化，`dG_separated` 是**打分函数相对值**，不等于实验结合自由能，只能同体系内排序。
4. 二硫键若只到 `coordinate_only`（未正式拓扑化），`dslf_fa13` 不参与打分，报告中会显式标注。
5. PyRosetta 需学术许可；凭据仅在安装时使用，运行时不依赖 license 文件。
6. 目前只覆盖 GABARAP 单靶点。

---

## 9. 执行顺序（无时间估算）

1. G1 环境闸门 → 产出 `env/pyrosetta-info.txt`
2. 脚本 11 输入解析层（G3 前置）
3. 脚本 11 受体移植 + RMSD 门控（G2）
4. 脚本 11 肽链建侧链 + 二硫键约束 + FastRelax
5. 脚本 11 界面打分 + 输出
6. 脚本 12 几何校验 + 报告合并
7. 脚本 13 驱动 → **8/20 子集冒烟** → 复核 G4/G5
8. cyclic 全量 160 → linear 对照 160
9. 文档：ISSUES §21+、RUNBOOK §11、README、manifest.json
