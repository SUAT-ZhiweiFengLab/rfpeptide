# 结果表格（RESULTS_TABLES）

本文件汇总 release 包内 `results/` 目录的定量结果，供论文正文、补充材料与审稿回复直接引用。

**所有数字均由 [`docs/_compute_tables.py`](_compute_tables.py) 从 `results/` 下的原始 CSV 现算得出**，
没有手工录入、没有从其他文档转抄。重算命令：

```bash
python3 docs/_compute_tables.py              # 打印全部表格数字
python3 docs/_compute_tables.py --self-check # 额外打印与预期值的 MATCH/MISMATCH 比对
```

若本文件与脚本输出不一致，**以脚本输出（即 CSV 实算）为准**，并应视为本文件的错误。

---

## 全局口径约定

以下四条口径贯穿全部表格，脚注不再重复：

1. **「成键」定义**：`disulfide_bonded` 列为真，或 Sγ–Sγ 终点距离 `sg_sg_post ≤ 2.5 Å`。
   阈值 2.5 Å 取自 [`scripts/12_verify_fullatom_outputs.py:42`](../scripts/12_verify_fullatom_outputs.py) `SS_SG_SG_MAX = 2.5`。
2. **二面角一律取绝对值**：`CB–Sγ–Sγ–CB` 的符号取决于原子编号方向，物理上与手性无关。
   「落在 60–120°」均指 `|dih|`。带符号口径在表 2 中单独列出以说明差异。
3. **`ok` 子集 vs 全量**：cyclic 的 160 行中有 1 行 `status = no_disulfide`（物理结论，非崩溃）。
   凡与能量/接触有关的统计，同时给出 `ok`（159 行）与全量（160 行）两种口径。
4. **`dE_interaction` 不是结合自由能**：它是 GB-Neck2 隐式溶剂下的单点能量差，不含熵、溶剂重排与构象弛豫。
   详见 [`docs/METHODS.md`](METHODS.md) §5 与 §7 局限③。

---

## 目录

| 表 | 内容 | 数据来源 |
|---|---|---|
| [表 1](#表-1流程产出) | 三阶段流程产出（骨架 / 序列 / 全原子重建） | manifest + 各期 CSV |
| [表 2](#表-2二硫键几何) | 二硫键几何（Sγ–Sγ 距离、CB–Sγ–Sγ–CB 二面角） | `results/phase3/*/reconstruction_log.csv` |
| [表 3](#表-3界面能量与接触数) | 界面能量与界面接触数 | `results/phase3/*/reconstruction_log.csv` + `verification.csv` |
| [表 4](#表-4闸门-g1-g4-g5-g6) | 闸门 G1′ / G4 / G5 / G6 | 判据引自 `docs/PHASE3_SUMMARY.md` §4，实测值现算 |
| [表 5](#表-5a-类候选a_best) | A 类候选（5 条，几何与能量同时达标） | `results/phase3/candidates_typical.csv` |
| [表 6](#表-6被拒与贴阈值候选) | 被拒（1 条）与贴阈值（10 条）候选 | 同上 + 两张 phase3 CSV |
| [表 7](#表-7可复现性与确定性证据) | 可复现性与确定性证据 | `docs/PHASE3_SUMMARY.md` §8.3 + CSV 交叉核对 |

---

## 表 1：流程产出

**数据来源**：`docs/manifest.json`（`runs[]`、`template_runs[]`）＋ `results/phase2/verification_template_{cyclic,linear}.csv`、`results/phase2/smoke/verification_smoke.csv`、`results/phase2/sequences/mpnn/*.fa`、`results/phase3/{cyclic,linear}/reconstruction_log.csv`。
**计算方式**：直接读 CSV 计数；`.fa` 文件中以 `>T=` 开头的记录计为 ProteinMPNN 设计序列，首条不带 `T=` 的记录为 native 输入序列。

### 1a. Phase 1 —— RFdiffusion 骨架生成 + ProteinMPNN 序列设计

| 项目 | 值 | 来源 |
|---|---|---|
| RFdiffusion 骨架设计数 | 10 | `manifest.json → runs[name=baseline].num_designs` |
| 通过全部校验的骨架 | 10 / 10 | `manifest.json → runs[name=baseline].passed_designs / total_designs` |
| 每条骨架校验项数 | 15 | `manifest.json → runs[name=baseline].checks_per_design` |
| ProteinMPNN 输入骨架数 | 10 | `manifest.json → runs[name=proteinmpnn].num_backbones` |
| 每条骨架生成序列数 | 8 | `manifest.json → runs[name=proteinmpnn].seqs_per_backbone` |
| **设计序列总数** | **80** | `manifest.json → runs[name=proteinmpnn].total_designed_seqs`，与 `.fa` 实算一致 |
| `.fa` 文件数 / `>T=` 记录数 | 10 / 80 | 实算 `results/phase2/sequences/mpnn/*.fa` |
| 同一批 `.fa` 中的 native 记录 | 10（每文件 1 条） | 实算；合计 `>` 记录 90 条 |

> **口径说明（重要）**：需求文档中 Phase 1 常被概括为「10 条骨架 / 10 条序列」。**实测是 10 条骨架、80 条设计序列**（10 骨架 × 8 序列）。
> 「10」只对骨架成立。此处的 80 与 `manifest.json` 的 `total_designed_seqs = 80` 以及 `.fa` 文件实算三方一致，不存在数据矛盾，只是表述层级不同。

### 1b. Phase 2 —— 模板法骨架 + 固定位点 ProteinMPNN

| 模式 | CSV 行数 | 骨架全通过 | `disulfide_plausible` 先验 | 设计序列数 | 序列全通过骨架 |
|---|---|---|---|---|---|
| cyclic | 20 | 20 | **8** | 160 | 20 |
| linear | 20 | 20 | **0** | 160 | 20 |
| smoke（冒烟） | 1 | 1 | — | 1 | 1 |

`manifest.json → template_runs[]` 与上表逐项一致：cyclic `num_designs=20`、`backbones_passed=20`、`sequences_passed=160`、`disulfide_plausible=8`；linear 对应 `20 / 20 / 160 / 0`。
smoke 行：`all_passed=True`、`design_len=16`、`receptor_len=115`、`cyclic=True`。

> `disulfide_plausible` 是 Phase 2 用 **Cα 代理量**（`CA3–CAL ≤ 6.5 Å`）给出的先验判定，不是实测 Sγ 距离。
> cyclic 的 8 个 tag 为 `cyclic_0, 4, 8, 13, 14, 15, 16, 19`。linear 的 0 是预期结果（线性肽首尾不相邻）。

### 1c. Phase 3 —— OpenMM 全原子重建

| 模式 | 行数 | `status` 分布 | 非空 `error` 行 |
|---|---|---|---|
| cyclic | 160 | ok **159** / no_disulfide **1** / error **0** | **0** |
| linear | 160 | ok **160** / no_disulfide 0 / error 0 | **0** |

> 唯一非 ok 行（`cyclic_7` s1）是**正确的物理否决**：起点 Sγ–Sγ 已达 9.189 Å 且撞入受体（`min_iface_dist = 1.772 Å`），最小化零步返回。
> `error` 列为空，说明流程本身没有失败。详见[表 6](#表-6被拒与贴阈值候选)与 [`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §7。

---

## 表 2：二硫键几何

**数据来源**：`results/phase3/cyclic/reconstruction_log.csv`（59 列 / 160 行）与 `results/phase3/linear/reconstruction_log.csv`（59 列 / 160 行）。
**计算方式**：对 `sg_sg_pre`、`sg_sg_post`、`dih_pre`、`cb_sg_sg_cb_post_abs` 四列分别取 min / median / max；零步判定为 `|sg_sg_post − sg_sg_pre| < 1e-9`；二面角区间按绝对值统计（带符号版本单列对照）。

### 2a. cyclic（n = 160）

| 指标 | min | median | max | 单位 |
|---|---|---|---|---|
| Sγ–Sγ 起点 `sg_sg_pre` | 3.278 | 9.004 | 14.326 | Å |
| Sγ–Sγ 终点 `sg_sg_post`（全 160） | 2.006 | 2.133 | 9.189 | Å |
| Sγ–Sγ 终点 `sg_sg_post`（ok 159） | **2.006** | **2.126** | **2.487** | Å |
| `\|CB–Sγ–Sγ–CB\|` 起点 `\|dih_pre\|` | 0.720 | 82.655 | 174.410 | ° |
| `\|CB–Sγ–Sγ–CB\|` 终点 `cb_sg_sg_cb_post_abs`（全 160） | 87.360 | 89.735 | 165.210 | ° |
| `\|CB–Sγ–Sγ–CB\|` 终点（ok 159） | **87.360** | **89.730** | **92.020** | ° |

### 2b. cyclic 计数类指标（n = 160）

| 指标 | 计数 | 说明 |
|---|---|---|
| `\|sg_sg_post − sg_sg_pre\| < 1e-9`（零步） | **1** | 即 `cyclic_7` s1，最小化未移动任何原子 |
| `sg_sg_post > 2.5 Å`（未成键） | **1** | 同上一条，同一行 |
| 成键行数（`sg_sg_post ≤ 2.5 Å`） | **159** | 成键率 **159/160 = 0.9938** |
| `dih_pre ∈ [60,120]°`（**带符号**） | 35 | 若误用带符号口径会低估 |
| **`\|dih_pre\| ∈ [60,120]°`（绝对值）** | **66** | **本报告采用的口径** |

> **为什么必须取绝对值**：`CB–Sγ–Sγ–CB` 的符号由原子在 Topology 中的编号顺序决定，正负号只反映观测方向，不反映几何质量。
> 取绝对值后 66/160 落在 60–120°，与 [`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §5 的「仅 66/160 落在 \|60–120\|°」一致；带符号口径只有 35/160，是口径误用，不是数据差异。

### 2c. linear 对照（n = 160）

| 指标 | min | median | max | 单位 |
|---|---|---|---|---|
| Sγ–Sγ 起点 `sg_sg_pre` | 19.454 | 26.154 | 36.090 | Å |
| Sγ–Sγ 终点 `sg_sg_post` | 17.532 | 26.130 | 36.013 | Å |
| `\|CB–Sγ–Sγ–CB\|` 起点 `\|dih_pre\|` | 0.040 | 87.050 | 178.070 | ° |
| `\|CB–Sγ–Sγ–CB\|` 终点 `cb_sg_sg_cb_post_abs` | 1.540 | 104.485 | 178.570 | ° |

linear 计数类：零步 **0** 行；`sg_sg_post > 2.5 Å` **160** 行；成键 **0/160 = 0.0000**；
`dih_pre ∈ [60,120]°` 带符号 11 行，`\|dih_pre\| ∈ [60,120]°` **45** 行。

> linear 的两个 Cys 位于肽链两端、首尾不相连，Sγ–Sγ 始终在 17–36 Å，因此「不成键」是构造决定的必然后果，不是失败。
> 这正是闸门 G5 的分离度依据（见[表 4](#表-4闸门-g1-g4-g5-g6)）。

---

## 表 3：界面能量与接触数

**数据来源**：`dE_interaction_kj` / `dE_interaction_kcal` 取自 `results/phase3/{cyclic,linear}/reconstruction_log.csv`；`iface_contacts` 取自 `results/phase3/{cyclic,linear}/verification.csv`（61 列），按 `(tag, sample)` 与 log 表 join。
**计算方式**：分别对 `ok` 子集与全量取 min / median / max；`dE > 0` 计正值行数；Pearson r 用手写公式在 `(iface_contacts, dE_interaction_kj)` 配对样本上计算（`_compute_tables.py: pearson()`）。

### 3a. cyclic

| 口径 | n | dE kJ/mol (min / med / max) | dE kcal/mol (min / med / max) | `dE > 0` 行数 | `iface_contacts` (min / med / max) | Pearson r |
|---|---|---|---|---|---|---|
| **ok** | **159** | **−204.7 / −98.0 / 354.6** | **−48.92 / −23.42 / 84.74** | **17** | **24.0 / 55.0 / 119.0** | **−0.0798** |
| 全量 | 160 | −204.7 / −97.9 / **12464.4** | −48.92 / −23.40 / **2979.07** | 18 | 24.0 / 54.5 / 119.0 | −0.0310 |

### 3b. linear（n = 160，全部 ok）

| dE kJ/mol (min / med / max) | dE kcal/mol (min / med / max) | `dE > 0` 行数 | `iface_contacts` (min / med / max) | Pearson r |
|---|---|---|---|---|
| −237.3 / −129.3 / 2623.8 | −56.73 / −30.91 / 627.11 | 5 | 12.0 / 51.0 / 141.0 | +0.2772 |

### 3c. 独立交叉核对

直接用 `verification.csv` 自带的 `dE_interaction_kj` 与 `iface_contacts` 两列重算，得到
cyclic ok 子集 n=159、**r = −0.0798**；linear n=160、**r = +0.2772**。
与 3a / 3b 的 join 结果完全一致，说明 join 键 `(tag, sample)` 无错配。

### 3d. 解读要点

1. **接触数不能当打分。** ok 组 r = −0.0798（全量 −0.031），线性组甚至反号（+0.2772）。接触多不等于结合好。
2. **反例可直接引用**：`cyclic_8` s1 有 96 个接触但 `dE = +354.6 kJ/mol（+84.7 kcal/mol）`；`cyclic_8` s7 有 108 个接触但 `dE = +296.1 kJ/mol（+70.8 kcal/mol）`。
3. **ok 组有 17 行为正值**（全量 18 行），意味着「已通过几何闸门」与「界面能量有利」是两个独立维度，不可互相替代。
4. **全量表 3 的最大值 12464.4 kJ/mol 完全由被拒行贡献**（`cyclic_7` s1）。做任何能量统计都必须剔除该行，否则均值与相关系数都会被单点污染——这是上下两行口径并列的原因。

> **与 [`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §5 的口径差异（已核对，非数据错误）**：
> - `iface_contacts` 中位：**ok 子集 = 55.0**，**全 160 行 = 54.5**。SUMMARY §5 表格列的是 54.5（全量口径）；本表 ok 行给出 55.0，两者都对。
> - `dE_interaction_kcal` 中位：**ok 子集 = −23.42**，**全 160 行 = −23.40**。差值仅来自被拒行的 +2979 kcal/mol 使中位点右移一位。

---

## 表 4：闸门 G1′ / G4 / G5 / G6

**数据来源**：判据列**逐字引用** `docs/PHASE3_SUMMARY.md` §4 的原文（不改写、不转述）；实测列由 `results/phase3/*` 两张 `reconstruction_log.csv` 与 `results/phase2/verification_template_cyclic.csv` 现算，环境信息取自 `environment/openmm-info.txt`。
**计算方式**：G4 取 Phase 2 判 `disulfide_plausible=True` 的 tag 集合，在 Phase 3 cyclic 中按 tag 汇总成键行数；G5 统计 linear 的成键数与 Sγ–Sγ 中位；G6 统计 `error` 非空行数。

| 闸门 | 判据（逐字引自 SUMMARY §4） | 本轮实测（现算） | 结论 |
|---|---|---|---|
| **G1′** 环境可用 | 「OpenMM 可 `import`，至少一个平台能建 Context，平台名入日志」 | OpenMM `8.6.0.dev-c6173db`、Python `3.10.22`、numpy `2.2.6`；`platforms_registered = [CUDA, OpenCL, CPU, Reference]`，`platforms_loadable = [OpenCL, CPU, Reference]`（CUDA 加载失败：`CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`）；320 行记录 `openmm_platform` **全为 `OpenCL`** | **通过** |
| **G4** 子集先验 | 「Phase 2 判 `disulfide_plausible` 的 8 个 tag 在 Phase 3 中成键 ≥ 6/8」 | Phase 2 plausible tag 实算 **8 个**（`cyclic_0/4/8/13/14/15/16/19`）；Phase 3 中 **64/64 行成键**（每个 tag 各 8/8） | **通过** |
| **G5** linear 分离度 | 「linear 不应形成二硫键」 | linear **0/160 成键**；Sγ–Sγ 终点 17.532–36.013 Å（中位 26.130）。分离度：cyclic 全量中位 2.133 Å → **12.25×**（与 SUMMARY/README 同口径）；cyclic ok 子集中位 2.126 Å → 12.29× | **PASS** |
| **G6** 无静默失败 | 「`error` 非空行数 = 0」 | 320 行中 `error` 非空 **0 行**；`status` 分布 = **ok 319 + no_disulfide 1**，该 1 条为物理结论 | **通过** |

G4 逐 tag 明细（全部 8/8）：

| tag | Phase 3 行数 | 成键行数 |
|---|---|---|
| `cyclic_diffused_ggc_cyclic_0` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_4` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_8` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_13` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_14` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_15` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_16` | 8 | 8 |
| `cyclic_diffused_ggc_cyclic_19` | 8 | 8 |
| **合计** | **64** | **64** |

> **G5 分离度的两个口径**：README 与 SUMMARY 引用的 **12.25×** 用 cyclic **全 160 行**中位（2.133 Å）；若用 **ok 子集**中位（2.126 Å）则为 **12.29×**。
> 两者都在 12.2–12.3× 区间，结论（linear 被 cleanly 分离）不变。本表并列给出，避免后续引用时数字对不上。
>
> **G4 历史口径提醒**：SUMMARY §4.1 已注明，早期文档的「Sγ–Sγ 2.054–2.181 Å、二面角 64.5–113.5°」出自 `--torsion-k 1000` 的旧子集批次；
> 现行默认 `--torsion-k 5000` 下 G4 子集的 Sγ–Sγ 为 2.005–2.338 Å（中位 2.088）、post 二面角 87.36–90.57°。**闸门结论 64/64 不变**。

---

## 表 5：A 类候选（A_best）

**数据来源**：`results/phase3/candidates_typical.csv`（24 列 / 160 行），筛选 `category == 'A_best'`。
**计算方式**：按 `rank_key` 升序排列。选取规则引自 `docs/PHASE3_SUMMARY.md` §12.1：
`|sg_sg_post − 2.03| ≤ 0.05` 且 `|二面角 − 90| ≤ 0.6°` 且 `iface_contacts ≥ 70` 且 `dE_interaction_kcal ≤ −20`。

| rank_key | tag | sample | n | Sγ–Sγ 终点 (Å) | \|二面角\| (°) | 接触数 | dE (kcal/mol) | 序列 |
|---|---|---|---|---|---|---|---|---|
| 37 | `cyclic_diffused_ggc_cyclic_8` | 3 | 22 | 2.047 | 89.85 | 80 | **−35.2** | `GGCEILEGWELLGASEEERKKC` |
| 53 | `cyclic_diffused_ggc_cyclic_8` | 8 | 22 | 2.038 | 90.22 | 84 | −30.0 | `GGCEILEGWELLGASEEERKKC` |
| 56 | `cyclic_diffused_ggc_cyclic_8` | 5 | 22 | 2.071 | 90.23 | 72 | −32.5 | `GGCPILEGWELLGASEEEQKKC` |
| 111 | `cyclic_diffused_ggc_cyclic_13` | 8 | 23 | 2.074 | 89.53 | 95 | −26.7 | `GGCMEDFDERVEKYKDDRLVPIC` |
| 124 | `cyclic_diffused_ggc_cyclic_13` | 4 | 23 | 2.031 | 90.57 | 98 | −24.4 | `GGCMENFDEDVEKYKEDKLVPIC` |

`category` 全分布（实算，与 `verify_release.py` 的回归断言一致）：
`A_best = 5`、`B_ok = 144`、`C_borderline = 10`、`D_rejected = 1`，合计 160。

> **两条必须同时说明的观察**：
> 1. **rank_key 与 category 是两套独立排序**。`rank_key` 只按「`|二面角 − 90|` 升序 → `sg_sg_post` 升序」编号，**不含能量**；
>    因此 A 类行的 rank_key 是 37/53/56/111/124 这类数值，而 C 类行反而可能排到 9/18。这是设计使然，不是排序错误。
> 2. **相同序列可落入不同局部极小**。rank 37 与 rank 53 的序列完全相同（`GGCEILEGWELLGASEEERKKC`，22 aa），Sγ 起点也相同（8.945 Å），
>    但终点分别为 2.047 / 2.038 Å，dE 分别为 −147.3 / −125.5 kJ/mol。这直接说明 `dE_interaction` 的差异有相当部分来自最小化落点而非序列本身——它是相对筛选量，不是绝对结合能。

---

## 表 6：被拒与贴阈值候选

**数据来源**：`results/phase3/candidates_typical.csv`（`category` 列）＋ `results/phase3/cyclic/reconstruction_log.csv`（59 列，全部诊断字段）＋ `results/phase3/cyclic/verification.csv`（61 列，独立复算字段）。按 `(tag, sample)` 三表 join。
**计算方式**：D 类直接取唯一 `status ≠ ok` 行并列出全部相关字段；C 类取 `sg_sg_post ≥ 2.472 Å` 的行并按 `rank_key` 升序。

### 6a. D_rejected —— 唯一被拒绝的行

| 字段 | 值 |
|---|---|
| tag / sample | `cyclic_diffused_ggc_cyclic_7` / s1 |
| 序列（n = 23） | `GGCEVSEEDSPEDRALEERYAPC` |
| `status` | `no_disulfide` |
| `status_geo`（verifier 独立判定） | `no_ss,clash` |
| Sγ–Sγ 起点 / 终点 | 9.189 / 9.189 Å（`\|post − pre\| = 0.000` → **最小化零步**） |
| `dih_pre` / `cb_sg_sg_cb_post_abs` | 165.21 / 165.21 °（verifier `cb_sg_sg_cb = 165.24°`） |
| `iface_contacts` / `min_iface_dist` / `clash_flag` | 53 / **1.772 Å** / **True** |
| `E_complex` / `E_peptide` / `E_receptor` | 1033510.9 / 410863.8 / 610182.7 kJ/mol |
| `dE_interaction` | **+12464.4 kJ/mol = +2979.07 kcal/mol** |
| 约束状态 | `ss_applied=True`、`ss_torsion_applied=True`、`cyx_applied=True`、`ss_covalent_bond=True` |
| `n_hg_removed` / `bb_restrained_atoms` / `min_iters_cap` | 2 / 554 / 5000 |
| `n_atoms_system` / `n_forces_system` / `wall_sec` | 2274 / 9 / 7.7 |
| `error` | 空 |

**拒绝理由（candidates 表 `note` 原文）**：「最小化零步，起点撞受体：Sγ 起点/post 均为 9.189 Å，E_complex 1.03e6 kJ/mol」。

> 这是**正确的否决**，不是流程 bug。该行的 Cys 侧链在 PDBFixer 补原子后直接落在受体内部，
> 起点能量已达 1.03×10⁶ kJ/mol，最小化器在容差内判定「已收敛」而零步返回。
> 详见 [`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §7 与 [`docs/ISSUES.md`](ISSUES.md)。
>
> 该行是唯一一条 `dE` 为 +2979 kcal/mol 的记录，表 3 必须把「ok 子集」与「全量」分开统计，正是因为它。

### 6b. C_borderline —— 10 条贴阈值

判据：`sg_sg_post ≥ 2.472 Å`（距 2.5 Å 上界余量 ≤ 0.028 Å）。按 `rank_key` 升序：

| rank_key | tag | sample | n | Sγ–Sγ 终点 (Å) | 二面角 (°) | 接触数 | dE (kcal/mol) |
|---|---|---|---|---|---|---|---|
| 9 | `cyclic_diffused_ggc_cyclic_10` | 3 | 16 | 2.475 | −90.06 | 39 | **+7.5** |
| 18 | `cyclic_diffused_ggc_cyclic_10` | 8 | 16 | 2.472 | −90.09 | 38 | **+6.2** |
| 19 | `cyclic_diffused_ggc_cyclic_10` | 6 | 16 | 2.477 | −90.09 | 36 | −1.8 |
| 73 | `cyclic_diffused_ggc_cyclic_10` | 5 | 16 | 2.475 | +89.69 | 35 | +1.0 |
| 77 | `cyclic_diffused_ggc_cyclic_10` | 7 | 16 | 2.478 | +89.68 | 36 | +0.2 |
| 81 | `cyclic_diffused_ggc_cyclic_10` | 4 | 16 | 2.486 | +89.67 | 34 | −8.9 |
| 84 | `cyclic_diffused_ggc_cyclic_10` | 1 | 16 | 2.475 | +89.66 | 32 | +6.4 |
| 153 | `cyclic_diffused_ggc_cyclic_11` | 6 | 22 | 2.487 | −91.99 | 43 | **−48.9** |
| 154 | `cyclic_diffused_ggc_cyclic_11` | 5 | 22 | 2.487 | −92.00 | 47 | **−47.6** |
| 155 | `cyclic_diffused_ggc_cyclic_11` | 4 | 22 | 2.485 | −92.02 | 43 | −46.5 |

来源分布：`cyclic_10` × **7**、`cyclic_11` × **3**；Sγ–Sγ 终点全部落在 **2.472 – 2.487 Å**。
与 [`docs/PHASE3_SUMMARY.md`](PHASE3_SUMMARY.md) §12.4 的同口径列表逐条一致。

> **为什么仍是 borderline 而不是 A 类**：这 10 条的几何（Sγ 2.47–2.49 Å、二面角 ≈ ±90°）已经合格，
> 但 Sγ 距理想 2.03 Å 多出 0.44–0.46 Å。`cyclic_10` 的 7 条还伴随 `iface_contacts ≤ 39`（A 类门槛是 ≥ 70）
> 与 `dE` 为正值；`cyclic_11` 的 3 条能量很好（−46 至 −49 kcal/mol），但接触数 43–47 未达 A 类门槛。
> 换言之：**几何过关、能量或接触未过关**，故列为「贴阈值、需人工复核」，不进入推荐集。

---

## 表 7：可复现性与确定性证据

**数据来源**：三平台重复性实验的原始记录在 `docs/PHASE3_SUMMARY.md` §8.3 与 §10（这些是运行日志派生的实验记录，不是 CSV 列）；`fix_seed` / `fix_platform` 的实际落盘取值由 `results/phase3/{cyclic,linear}/reconstruction_log.csv` 现算核对。
**计算方式**：spread = 同配置多次重复的 `max − min`；`fix_seed` / `fix_platform` 取两张 log 表对应列的 distinct 值集合。

| 配置 | Sγ–Sγ 起点三次重复 (Å) | 极差 spread | 是否确定 |
|---|---|---|---|
| 默认 OpenCL（`--fix-seed` 未生效） | 5.1421 / 5.1767 / 5.1622 | **0.0346** | 否 |
| **Reference + `--fix-seed 20241127`** | **6.840038 × 3** | **0.000000** | **是** |
| Reference + `seed=None` | 6.767 / 9.497 | **2.730** | 否 |

**机制解释**：`PDBFixer.addMissingAtoms()` 有**两个独立随机源**——
(1) `LangevinIntegrator` 的种子（`pdbfixer.py:1281-1283`；新原子间距 < 1.3 Å 时还会跑 10×200 步 Langevin 抖动，`pdbfixer.py:1308-1310`）；
(2) `mm.Context(system, integrator)` **未指定平台**（`pdbfixer.py:1284-1287`），落到 OpenCL 后浮点归约顺序不定。
**只锁平台不锁种子时 spread 达 2.730 Å（第三行）；只锁种子不锁平台时 spread 0.0346 Å（第一行）；两者同时锁才得到逐位一致（第二行）。**

生产运行的固定值（由 CSV 现算核对）：

| 项 | 值 | 覆盖情况 |
|---|---|---|
| `fix_seed` | `20241127` | cyclic + linear 共 **320 行，单一取值** |
| `fix_platform` | `Reference` | 同上，单一取值 |
| `openmm_platform`（最小化后端） | `OpenCL` | 同上，单一取值 |

`manifest.json → phase3_fullatom.determinism` 的原话记录：
> `fix_seed = 20241127`、`fix_platform = "Reference"`、
> evidence = 「Reference+固定种子 3 次重复 Sγ–Sγ 起点 spread=0.000000；默认 OpenCL 下 spread=0.0346（ISSUES §33 缺陷 C）」

> **补充说明**：生产运行刻意采用「**PDBFixer 用 Reference 平台**（保证补原子确定性）＋ **最小化用 OpenCL**（速度）」的混合配置。
> §10 记录显示，即便此配置下同一命令三次重复，`sg_sg_post` 仍有约 **0.008 Å** 的残余抖动（2.084 / 2.083 / 2.076），
> 这是 OpenCL 最小化的浮点归约顺序所致，不影响几何分类（三者在 2.5 Å 阈值下同为「成键」）。

---

## 附录：与预期值的一致性核对

本表对应 `python3 docs/_compute_tables.py --self-check` 的输出。

| 项目 | 预期值 | 实算值 | 结论 |
|---|---|---|---|
| 表 2 零步行数 | 1 | **1** | ✅ MATCH |
| 表 2 `sg_sg_post > 2.5 Å` 行数 | 1 | **1** | ✅ MATCH |
| 表 2 `dih_pre ∈ [60,120]°` | 66 / 160 | **66 / 160（绝对值口径）** | ✅ MATCH（须注明取绝对值） |
| 表 3 Pearson r(iface, dE) | −0.08 | **−0.0798** | ✅ MATCH |
| 表 3 cyclic ok `iface_contacts` 中位 | 54.5 | **55.0（ok）/ 54.5（全量）** | ⚠ 口径差异，两者皆成立 |
| 表 3 cyclic `dE_kcal` 中位 | −23.40 | **−23.42（ok）/ −23.40（全量）** | ⚠ 口径差异，两者皆成立 |
| Phase 1 产出 | 「10 序列」 | **10 骨架 / 80 设计序列** | ⚠ 表述层级不同，实算 80 |

**三项需要明确告知读者的口径差异**（均非数据错误）：

1. **`iface_contacts` 与 `dE_kcal` 的中位**：ok 子集（159 行）与全量（160 行）差一个样本位，
   数值分别为 55.0 vs 54.5、−23.42 vs −23.40。本文件在表 3 中并列给出两套口径。
2. **`dih_pre` 的区间统计必须取绝对值**：带符号只有 35/160，取绝对值才是 66/160。
   凡是引用「66/160」的地方都必须写明是 `|dih|`。
3. **Phase 1 的「10」指骨架数**：ProteinMPNN 每骨架 8 条，设计序列总数是 **80**。
   论文中若写「10 条序列」会与 `manifest.json` 的 `total_designed_seqs = 80` 冲突。

其余所有数字与 `manifest.json`、`docs/PHASE3_SUMMARY.md`、`README.md` 逐项一致；
`verify_release.py` 的回归断言（160 行 / 159 ok / 成键率 0.9938±1e-4 / linear 0 成键 / 类别 5-144-10-1）全部由本文件的同一批 CSV 复算通过。
