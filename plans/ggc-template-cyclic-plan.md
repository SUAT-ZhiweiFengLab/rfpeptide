# GGC + 可变长度 + C 模板环肽生成流程 — 架构设计

## 1. 目标产物定义

单条设计链（RFdiffusion 输出链 A）的序列必须是：

```
G  G  C  [ N 个真实氨基酸 ]  C
1  2  3   4 ........ L-1     L
```

- 前缀固定 `GGC`（3 残基）
- 后缀固定 `C`（1 残基，与第 3 位 Cys 形成二硫键完成环化）
- 中间 N 由 ProteinMPNN 生成，`N ∈ [12, 21]`
- 总长 `L = N + 4 ∈ [16, 25]`

受体链（GABARAP，链 B，115 残基）保持基线行为不变。

## 2. 现有基线与新需求的差异

| 维度 | 基线 `04` + `06` | 新流程 |
|---|---|---|
| 设计链长度 | 12–18 | 16–25 |
| 骨架序列 | 全 GLY（mask token 21） | 1,2=GLY；3,L=CYS |
| MPNN 设计范围 | 链 A 全部位置 | 仅中间 `4..L-1` |
| 环化约束 | `cyclic=True` + `tied_positions` 首尾同残基 | 肽键环闭合 和/或 Cys3–CysL 二硫键，**取消 tied_positions** |
| 输出校验 | 长度区间 + poly-Gly + 首尾 Cα 距离 | 上述 + `seq.startswith('GGC')` + `seq.endswith('C')` |

## 3. 方案可行性判定（基于源码，非推测）

### 方案 A（partial diffusion + provide_seq）：**不可用于可变长度**

证据链：

1. [`model_runners.py:341-346`](rfpeptides-baseline/repos/RFdiffusion/rfdiffusion/inference/model_runners.py:341)
   `partial_T` 分支硬断言 `xyz_27.shape[0] == L_mapped` 且 `hal_idx0 == ref_idx0`，
   即输入 PDB 的残基数必须**精确等于** contig 推出的输出总长，且不允许任何编号偏移。
2. [`contigs.py:207-211`](rfpeptides-baseline/repos/RFdiffusion/rfdiffusion/contigs.py:207)
   contig 中的 `16-25` 会在 `get_sampled_mask` 里被随机采样成**单一确定长度**，
   因此每次运行的 `L_mapped` 都不同，不可能同时满足 1 的断言。
3. [`model_runners.py:379-380`](rfpeptides-baseline/repos/RFdiffusion/rfdiffusion/inference/model_runners.py:379)
   `provide_seq` 走 `seq_t[self.mask_seq.squeeze()] = seq_orig[self.mask_seq.squeeze()]`，
   是长度必须相等的布尔索引 —— 与 1 的约束互相印证。
4. [`contigs.py:124-132`](rfpeptides-baseline/repos/RFdiffusion/rfdiffusion/contigs.py:124)
   注释明确 `used only for partial diffusion`。

**结论**：方案 A 若要用，必须为 `L ∈ {16,...,25}` 的每一个长度单独准备一份模板 PDB（序列形如
`GGC GGG...G C` 且含受体链），共 10 份模板 + 10 次独立运行，且每个长度内的 N 无法变化，
只能靠改模板长度来覆盖 N 的取值。代价高、产物长度分布不可控，且与“可变长度”目标冲突。

### 方案 B（骨架阶段保持去 novo + 序列阶段强制模板）：**推荐**

理由：

1. 骨架阶段 `contigs=[16-25 A3-117/0]` 天然给出 16–25 的可变长度，
   `N = L - 4` 自动落在 `[12, 21]`，无需任何后处理采样。
2. `run_inference.py` 的写出规则是
   `final_seq = where(argmax(seq_init) == 21, 7, argmax(seq_init))`
   （[`run_inference.py:123-127`](rfpeptides-baseline/repos/RFdiffusion/scripts/run_inference.py:123)），
   即骨架 PDB 中 mask 位点一律写成 GLY。所以骨架阶段的序列**只可能**是 poly-Gly，
   要得到 `GGC`/`C` 只能在下游改写残基名。
3. ProteinMPNN 的 `--fixed_positions_jsonl` 语义是
   `fixed_position_mask[pos-1] = 0.0`（[`protein_mpnn_utils.py:306-311`](rfpeptides-baseline/repos/ProteinMPNN/protein_mpnn_utils.py:306)），
   它只表示“该位点不重新采样”，**位点残基来自输入 PDB 既有身份**。
   因此必须先改写 PDB 残基名，`fixed_positions` 才能把 GGC/C 固定住。

方案 B 的核心即：**骨架 poly-Gly → 残基名模板化 → MPNN 只设计中间段**。

## 4. 流程架构

```mermaid
flowchart TD
    A[输入 7zkr_GABARAP.pdb] --> B[Stage1 骨架生成 07 脚本]
    B --> C[contig 采样长度 16 到 25]
    C --> D[poly-Gly 骨架 PDB 链A 加 受体链B]
    D --> E{环化模式}
    E --> E1[模式 cyclic 默认 肽键头尾闭合]
    E --> E2[模式 linear 仅 Cys 二硫键闭合]
    E1 --> F[Stage2 残基名模板化]
    E2 --> F
    F --> G[位置 1 2 置 GLY 位置 3 与 L 置 CYS]
    G --> H[生成 fixed_positions jsonl 标记 1 2 3 L]
    H --> I[ProteinMPNN 只采样中间 N 位 禁止 Cys]
    I --> J[Stage3 三重校验]
    J --> K[FASTA 级 前缀 GGC 后缀 C 长度 16 到 25]
    J --> L[PDB 级 链长 环闭合 与 Cys3 到 CysL 距离]
    J --> M[统计级 通过率汇总 csv 与 md]
    K --> N[产出归档 与 manifest]
    L --> N
    M --> N
```

## 5. 环化语义决策点（必须先定）

`cyclic=True` 的闭合逻辑在
[`model_runners.py:296-301`](rfpeptides-baseline/repos/RFdiffusion/rfdiffusion/inference/model_runners.py:296)：
按 `cyc_chains` 把**整条链**标记为环，闭合发生在链的**第 1 位与第 L 位**之间。
无法只把 `3..L` 区间设为环。由此推出几何后果：

| 模式 | 参数 | 闭合键 | Cys3 与 CysL 的 Cα 距离（预期） | 化学含义 |
|---|---|---|---|---|
| `cyclic` | `cyclic=True`, `cyc_chains='a'` | 肽键 1↔L | 约 8–11 Å（偏大） | 双环：肽键大环 + 可能无法成二硫键 |
| `linear` | `cyclic=False` | 无 | 视骨架而定，需过滤 ≤ 6.5 Å | 单环：仅 Cys3–CysL 二硫键 |

二硫键成立的判据是 `Sγ–Sγ ≈ 2.05 Å`，对应 `Cα–Cα ≈ 4.5–6.5 Å`。
poly-Gly 骨架没有 SG 原子，因此只能计算 Cα–Cα 作为**代理指标**并在报告中注明。

推荐默认：`cyclic=True` 仍保留（基线已验证环闭合、结构质量更可控），
同时强制输出 `Cα3–CαL` 距离列，二硫键是否能成交由下游评估；
并把 `linear` 作为可选模式一并实现，便于对比。

## 6. 文件级改动清单

| 文件 | 类型 | 作用 |
|---|---|---|
| `scripts/07_run_template_baseline.sh` | 新建 | 骨架阶段；`contigs=[16-25 A3-117/0]`，`MODE=cyclic|linear`，`DIAL=smoke|full` |
| `scripts/08_run_proteinmpnn_fixed.sh` | 新建 | 模板化 + MPNN 定长设计；写 `outputs/templated/*.pdb`、`outputs/mpnn_fixed_specs/*.jsonl`、`outputs/mpnn_fixed/<design>/seqs/*.fa` |
| `scripts/09_verify_template_outputs.py` | 新建 | FASTA + PDB 双重校验，输出 `verification_template.csv/.md` |
| `scripts/04_run_baseline.sh` | 不改 | 保留基线可复现性 |
| `docs/RUNBOOK.md` | 追加 | 新增 Stage 1/2/3 章节与参数表 |
| `docs/ISSUES.md` | 追加 | 记录 `provide_seq` 与 `partial_T` 长度强耦合这一限制（方案 A 不可行的证据） |

`07` 的关键参数（相对 `04` 仅两处变化）：

```bash
'contigmap.contigs=[16-25 A3-117/0]'   # 由 12-18 改为 16-25
inference.cyclic=True                  # linear 模式下改为 False
inference.cyc_chains='a'               # linear 模式下不传
ppi.hotspot_res="['A51','A52','A50','A48','A62','A65']"  # 不变，仍触发 Complex_base_ckpt.pt
```

`08` 的关键参数：

```bash
--pdb_path outputs/templated/<design>.pdb
--pdb_path_chains A
--fixed_positions_jsonl outputs/mpnn_fixed_specs/<design>.jsonl   # {"<stem>": {"A": [1,2,3,L]}}
--omit_AA C                                                        # 中间位点禁止游离 Cys
--num_seq_per_target 8 --sampling_temp 0.1 --seed 37               # 与基线一致
--path_to_model_weights <repo>/soluble_model_weights --model_name v_48_020
# 注意：不再传 --tied_positions_jsonl
```

## 7. 校验规则（`09` 脚本）

FASTA 级（逐条序列）：
1. `seq[0:3] == 'GGC'`
2. `seq[-1] == 'C'`
3. `16 <= len(seq) <= 25`
4. `seq[3:-1]` 中每个字符都属于 20 种标准氨基酸，且**不含 `C`**
5. `len(seq) - 4 == N` 且 `12 <= N <= 21`

PDB 级（逐条骨架）：
6. 链 A 残基数等于 FASTA 长度
7. 链 B 残基数 == 115
8. 链 A 首尾 Cα 距离（cyclic 模式 < 5.7 Å）
9. `Cα3`–`CαL` 距离（仅记录 + 标注 `disulfide_plausible = d <= 6.5`）
10. `.trb` 存在且 `config.contigmap.contigs` 含 `16-25`

## 8. 风险与对策

| 风险 | 对策 |
|---|---|
| 改写残基名后 ProteinMPNN 报原子缺失 | 只改第 18–20 列残基名，N/CA/C/O 坐标原样保留；GLY 与 CYS 均属标准 20 字母表 |
| `--omit_AA C` 误伤固定位点 | `sample()` 中 `S = where(chain_M_pos>0, S, S_true)`，固定位点回填 `S_true`，不受 omit 影响 |
| `cyclic=True` 下 Cα3–CαL 过大 | 报告中显式输出该距离并给出 `disulfide_plausible` 布尔列，不做静默假设 |
| 长度区间若与打分/长度采样冲突 | `get_sampled_mask` 对 `16-25` 直接 `randint`，无梯度冲突；已由基线同类 contig 验证 |
| 单体模式需 `Base_ckpt.pt` | 本流程保留 6 个 hotspot，仍走 `Complex_base_ckpt.pt`，无需补下权重 |

## 9. 与用户原始诉求的映射

- “前缀固定 GGC / 后缀固定 C” → Stage2 残基名模板化 + `fixed_positions` 标记
- “中间 N 由 ProteinMPNN 生成，N ∈ [12,21]” → Stage1 `contigs=[16-25 ...]`，Stage2 只设计 `4..L-1`
- “头尾 Cys 形成二硫键或肽键环化” → 提供 `cyclic` 与 `linear` 两种模式
- “输出必须以 GGC 开头、C 结尾” → Stage3 校验规则 1、2
- “方案 A 不可行再用方案 B” → 第 3 节已给出方案 A 的源码级不可行证据，直接采用方案 B

## 10. 决策确认（已由用户裁决）

| 决策项 | 结论 |
|---|---|
| 环化主模式 | `cyclic=True` + `cyc_chains='a'`，即肽键头尾闭合（第 1 位 ↔ 第 L 位） |
| 对照模式 | 同时实现 `linear`（`cyclic=False`）作为对比分支 |
| 校验要求 | 强制输出 `Cα3–CαL` 距离列与 `disulfide_plausible` 布尔列，不做任何静默假设 |

因此 `07` 脚本以 `MODE` 参数区分两条产线：

- `MODE=cyclic` → 输出 `outputs/templated_cyclic/`，传 `inference.cyclic=True` 与 `inference.cyc_chains='a'`
- `MODE=linear` → 输出 `outputs/templated_linear/`，传 `inference.cyclic=False` 且不传 `cyc_chains`

两条产线共用同一个 `08` 与 `09`：`08` 递归遍历两个骨架目录，`09` 按目录分别汇总，
并在报告中按 `MODE` 分组给出 `Cα3–CαL` 分布与 `disulfide_plausible` 通过率。
