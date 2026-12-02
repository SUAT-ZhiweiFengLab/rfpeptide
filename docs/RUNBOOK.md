# RFpeptides 运行手册（RUNBOOK）

> 本文件为 release 副本；路径已参数化，`<REPO_ROOT>` 指仓库根目录，`$CONDA_BASE` 指 conda 安装根。

> 从零到完成「GABARAP 环肽骨架生成 + ProteinMPNN 序列设计」的完整可复现流程。
> 环境细节见 [`ENVIRONMENT.md`](ENVIRONMENT.md)；踩坑记录见 [`ISSUES.md`](ISSUES.md)。

约定：

```bash
ROOT=<REPO_ROOT>
PY=$CONDA_BASE/envs/rfpeptides/bin/python
REPO=$ROOT/repos/RFdiffusion
MPNN=$ROOT/repos/ProteinMPNN
```

---

## 0. 一页速览（已完成状态复跑）

```bash
# 1) 环境（幂等，会重建）
bash $ROOT/scripts/02_create_env.sh

# 2) 权重（默认只下 Complex_base_ckpt.pt）
bash $ROOT/scripts/03_fetch_weights.sh

# 3) 冒烟：1 个 design，约 0.5 min
bash $ROOT/scripts/04_run_baseline.sh smoke

# 4) 正式基线：10 个 design，约 5 min
bash $ROOT/scripts/04_run_baseline.sh full

# 5) 产物验证：15 项检查
$PY $ROOT/scripts/05_verify_outputs.py --dir $ROOT/outputs/baseline \
    --out-prefix $ROOT/outputs/verification

# 6) ProteinMPNN 序列设计：10 骨架 × 8 序列，环化首尾 tied
bash $ROOT/scripts/06_run_proteinmpnn.sh
```

GGC + 可变长度 + C 模板环肽（第二轮流程，详见第 10 节）：

```bash
# 7) 骨架：cyclic 主模式 20 designs / linear 对照 20 designs
bash $ROOT/scripts/07_run_template_baseline.sh cyclic full
bash $ROOT/scripts/07_run_template_baseline.sh linear full

# 8) 序列：每条骨架 8 条，冻结 GGC 与 C，只设计中间 N 位
NUM_SEQ=8 bash $ROOT/scripts/08_run_proteinmpnn_fixed.sh all

# 9) 校验：两份报告，均应为 20/20 骨架、160/160 序列
$PY $ROOT/scripts/09_verify_template_outputs.py --mpnn-root $ROOT/outputs/mpnn_fixed \
    --pdb-root $ROOT/outputs/templated_cyclic \
    --out-prefix $ROOT/outputs/verification_template_cyclic --mode cyclic
$PY $ROOT/scripts/09_verify_template_outputs.py --mpnn-root $ROOT/outputs/mpnn_fixed \
    --pdb-root $ROOT/outputs/templated_linear \
    --out-prefix $ROOT/outputs/verification_template_linear --mode linear
```

预期终态：`outputs/baseline/*.pdb|.trb` 各 10 个、`outputs/verification.md` 显示 **10 / 10 PASS**、
`outputs/mpnn/*/seqs/*.fa` 各 9 条记录（1 条 native + 8 条设计）。

---

## 1. 环境构建

```bash
bash $ROOT/scripts/02_create_env.sh
```

脚本 5 个阶段：

| 阶段 | 动作 |
|---|---|
| 1/5 | 若存在同名环境先删除（幂等） |
| 2/5 | `conda create python=3.9 pip`（NJU conda-forge，`--override-channels`） |
| 3/5 | `pytorch=2.3.1=cuda120_py39*`（显式 build string，防拿到 CPU 变体） |
| 4/5 | `dgl=2.3.0=cuda120*` |
| 5/5 | pip：numpy<2 / e3nn==0.3.3 / hydra / omegaconf / pyrsistent … + `torchdata==0.7.1`（单独装，便于定位） |

脚本末尾自带 GPU 自检（`torch.randn(64,64) @ ...`），输出 `gpu matmul ok` 即通过。

验证：

```bash
$PY -c "import torch,dgl,e3nn;print(torch.__version__,torch.version.cuda,torch.cuda.is_available(),dgl.__version__,e3nn.__version__)"
# 2.3.1.post300 12.0 True 2.3.0 0.3.3
```

---

## 2. 获取代码

```bash
cd $ROOT
git clone -b rfpeptides https://github.com/RosettaCommons/RFdiffusion.git repos/RFdiffusion
git clone https://github.com/dauparas/ProteinMPNN.git repos/ProteinMPNN

git -C repos/RFdiffusion rev-parse HEAD   # 3ecb01f2423e90ed524a70a1bcf02a2a249a64ac
git -C repos/ProteinMPNN rev-parse HEAD   # 8907e6671bfbfc92303b5f79c4b5e6ce47cdef57
```

确认输入结构存在：

```bash
ls -l $REPO/examples/input_pdbs/7zkr_GABARAP.pdb
```

---

## 3. 下载权重

```bash
bash $ROOT/scripts/03_fetch_weights.sh            # 只下 Complex_base_ckpt.pt（本例所需）
# bash $ROOT/scripts/03_fetch_weights.sh --all      # 额外下 Base_ckpt.pt
# bash $ROOT/scripts/03_fetch_weights.sh --background --all
```

脚本特性：

- 优先 `aria2c -x16 -s16 -k1M -c`（16 连接分片 + 断点续传），无 aria2c 则回退 `wget -c`
- 以**字节数精确匹配**作为完成判据（`Complex_base_ckpt.pt` = 483,619,179）
- 日志追加到 `weights/download.log`

校验：

```bash
ls -l $ROOT/weights/rfdiffusion/
stat -c%s $ROOT/weights/rfdiffusion/Complex_base_ckpt.pt   # 483619179
md5sum $ROOT/weights/rfdiffusion/Complex_base_ckpt.pt      # 7a5d99f3c8bede52d9240f79a99bc30b
```

挂软链（若尚未建立）：

```bash
ln -sfn $ROOT/weights/rfdiffusion/Complex_base_ckpt.pt $REPO/models/Complex_base_ckpt.pt
ln -sfn $ROOT/weights/rfdiffusion/Base_ckpt.pt         $REPO/models/Base_ckpt.pt
```

> 为什么不需要 `Base_ckpt.pt`：`model_runners.py:84-86` 在 `ppi.hotspot_res` 非空且非 scaffoldguided 时
> 选 `Complex_base_ckpt.pt`。官方示例设置了 hotspot，故走 Complex 分支。

---

## 4. 冒烟测试（先验证链路，别急着跑全量）

```bash
bash $ROOT/scripts/04_run_baseline.sh smoke
```

- 1 个 design，输出前缀 `outputs/smoke/diffused_binder_cyclic`
- 实测 **0.50 min**，产出 `.pdb`(35,108 B) / `.trb`(40,532 B) / `traj/`
- 日志：`logs/smoke_<timestamp>.log`，末尾应见 `Finished design in 0.50 minutes`

快速核对 `.trb`：

```bash
$PY - <<'PY'
import pickle
d = pickle.load(open("<REPO_ROOT>/outputs/smoke/diffused_binder_cyclic_0.trb","rb"))
print(sorted(d.keys())[:6], "...")
print("device:", d["device"], "time:", round(float(d["time"]),2))
print("sampled_mask:", d["sampled_mask"])
import numpy as np; print("plddt:", d["plddt"].shape, d["plddt"].mean())
PY
```

---

## 5. 正式基线（10 个 design）

```bash
bash $ROOT/scripts/04_run_baseline.sh full
```

脚本内与官方示例逐项对应的参数（**完全照抄**，仅把 `num_designs` / `output_prefix` 参数化）：

```bash
$PY ./scripts/run_inference.py \
  --config-name base \
  inference.output_prefix="$PREFIX" \
  inference.num_designs=10 \
  'contigmap.contigs=[12-18 A3-117/0]' \
  inference.input_pdb="$REPO/examples/input_pdbs/7zkr_GABARAP.pdb" \
  inference.cyclic=True \
  diffuser.T=50 \
  inference.cyc_chains='a' \
  ppi.hotspot_res="['A51','A52','A50','A48','A62','A65']"
```

参数含义：

| 参数 | 含义 |
|---|---|
| `contigmap.contigs=[12-18 A3-117/0]` | 新设计链长 12–18 残基；`A3-117/0` 固定为靶点链 A 的 3–117 残基参照 |
| `inference.cyclic=True` | 生成环形（环化）骨架 |
| `inference.cyc_chains='a'` | `a` = 第一条新设计链，作为成环链 |
| `ppi.hotspot_res=[...]` | 约束结合位点，同时触发 Complex 权重 |
| `diffuser.T=50` | 扩散步数 |

实测：10/10 完成，单条 **0.46–0.50 min**，总计约 5 min。日志 `logs/full_<timestamp>.log`，
另存 `logs/full_run.out`。

产物：

```
outputs/baseline/diffused_binder_cyclic2_{0..9}.pdb
outputs/baseline/diffused_binder_cyclic2_{0..9}.trb
outputs/baseline/traj/
```

> 注意：`diffused_binder_cyclic2` 这个 `2` 来自脚本里的固定前缀，与设计序号无关；序号是末尾的 `_0.._9`。

---

## 6. 产物验证

```bash
$PY $ROOT/scripts/05_verify_outputs.py \
    --dir $ROOT/outputs/baseline \
    --out-prefix $ROOT/outputs/verification
```

15 项检查：

| # | 检查项 | 判据 |
|---|---|---|
| 1 | `pdb_exists` | PDB 存在且非空 |
| 2 | `trb_exists` | TRB 存在且非空 |
| 3 | `trb_is_pickle_dict` | `.trb` 能被 `pickle.load` 成 dict |
| 4 | `trb_has_required_keys` | 含 `config/plddt/device/time` |
| 5 | `ran_on_gpu` | `device` 含 `NVIDIA`/`cuda` |
| 6 | `plddt_present` | `plddt` 可转换且均值 ∈ (0,1] |
| 7 | `cyclic_enabled` | 配置中 `cyclic=True` |
| 8 | `cyc_chain_is_a` | 配置中 `cyc_chains='a'` |
| 9 | `hotspots_configured` | 热点数 ≥1（本例 6 个） |
| 10 | `has_2_chains` | 结构含 2 条链 |
| 11 | `design_len_in_range` | 设计链长 ∈ [12,18] |
| 12 | `receptor_len_ok` | 受体链 115 残基 |
| 13 | `ring_closure_plausible` | 首尾 Cα–Cα < 5.7 Å |
| 14 | `design_chain_poly_gly` | 设计链残基名全为 `GLY`（骨架阶段正常） |
| 15 | `receptor_keeps_real_seq` | 受体链保留真实序列（非全 GLY） |

实测结果（`outputs/verification.md`）：

| 设计 | 结果 | 环肽长度 | 受体长度 | 首尾Cα (Å) | 平均 pLDDT | 耗时(s) |
|---|---|---|---|---|---|---|
| cyclic2_0 | PASS | 12 | 115 | 3.737 | 0.9957 | 28.03 |
| cyclic2_1 | PASS | 18 | 115 | 3.822 | 0.9968 | 25.77 |
| cyclic2_2 | PASS | 14 | 115 | 3.793 | 0.9964 | 27.14 |
| cyclic2_3 | PASS | 16 | 115 | 3.804 | 0.9950 | 27.32 |
| cyclic2_4 | PASS | 18 | 115 | 3.795 | 0.9947 | 27.27 |
| cyclic2_5 | PASS | 14 | 115 | 3.799 | 0.9956 | 27.38 |
| cyclic2_6 | PASS | 14 | 115 | 3.780 | 0.9958 | 25.99 |
| cyclic2_7 | PASS | 17 | 115 | 3.779 | 0.9959 | 26.85 |
| cyclic2_8 | PASS | 12 | 115 | 3.796 | 0.9969 | 26.87 |
| cyclic2_9 | PASS | 12 | 115 | 3.771 | 0.9973 | 26.87 |

> pLDDT 高达 0.99+ 属于扩散模型对自身生成结构的自评置信度，**不等于**实验可成药性。
> 首尾 Cα 距离 3.77–3.82 Å 与肽键 Cα–Cα 距离（≈3.8 Å）一致，说明成环几何自洽。

---

## 7. ProteinMPNN 序列设计

```bash
bash $ROOT/scripts/06_run_proteinmpnn.sh
```

对每条骨架执行：

```bash
$PY protein_mpnn_run.py \
  --pdb_path "$pdb" \
  --pdb_path_chains A \
  --path_to_model_weights "$MPNN/soluble_model_weights" \
  --model_name v_48_020 \
  --num_seq_per_target 8 \
  --sampling_temp 0.1 \
  --batch_size 1 \
  --seed 37 \
  --tied_positions_jsonl "$TIED_DIR/<design>.jsonl" \
  --out_folder "$OUT_ROOT/<design>"
```

关键点：

- `--pdb_path_chains A`：只设计环肽链 A，**固定**受体链 B（GABARAP 保持天然序列）。
- `--tied_positions_jsonl`：把链 A 的第 1 位与第 n 位绑成同一位点，保证**环化首尾残基相同**。
  文件格式是 **JSONL（每行一个 JSON 对象）**，结构：

  ```json
  {"diffused_binder_cyclic2_0": [{"A": [1, 12]}]}
  ```

  位置是**链内 1-based 序号**，不是 PDB 里的 resseq；内部按 `start_idx + pos - 1` 取值。
- `soluble_model_weights` + `v_48_020`：可溶短肽场景。
- `sampling_temp=0.1`：低温柔和采样，序列多样性适中。

若 tied 模式未生成 fasta，脚本自动回退为**不 tied**重试（仅保底，实测 10/10 均 tied 成功）。

输出：

```
outputs/mpnn/<design>/seqs/<design>.fa
outputs/mpnn_tied/<design>.jsonl
```

### 7.1 实测结果

每条 fasta 含 1 条 native（全 GLY）+ 8 条设计序列，共 **80 条设计序列**：

| 设计 | 长度 | 序列数 | 首条设计序列 | 首尾一致 |
|---|---|---|---|---|
| cyclic2_0 | 12 | 8 | `GDTPYEKLLDGG` | ✅ |
| cyclic2_1 | 18 | 8 | `EDKKELEKLGYEGLDLSE` | ✅ |
| cyclic2_2 | 14 | 8 | `EVPEEEDAIPIAKE` | ✅ |
| cyclic2_3 | 16 | 8 | `DIGKELAKLGVAPETD` | ✅ |
| cyclic2_4 | 18 | 8 | `LTGEEQEEGDETAEFESL` | ✅ |
| cyclic2_5 | 14 | 8 | `IPSNPDESPVIAEI` | ✅ |
| cyclic2_6 | 14 | 8 | `SGDCEEEDDSCLLS` | ✅ |
| cyclic2_7 | 17 | 8 | `LETGTEEILDEESMKKL` | ✅ |
| cyclic2_8 | 12 | 8 | `AELFPELPGSSA` | ✅ |
| cyclic2_9 | 12 | 8 | `EDPEMRELGSLE` | ✅ |

环化首尾一致：**10 / 10**。

自查脚本：

```bash
$PY - <<'PY'
import glob, os
ok = 0; tot = 0
for fa in sorted(glob.glob("<REPO_ROOT>/outputs/mpnn/*/seqs/*.fa")):
    seqs = [l.strip() for l in open(fa) if not l.startswith(">")]
    seqs = [s for s in seqs if s]
    tot += len(seqs) - 1                      # 去掉 native
    for s in seqs[1:]:
        if s[0] == s[-1]: ok += 1
print(f"设计序列 {tot} 条, 首尾一致 {ok} 条")
PY
```

---

## 8. 换靶点 / 换参数

改 3 处即可（以 [`scripts/04_run_baseline.sh`](../scripts/04_run_baseline.sh) 为模板）：

1. `inference.input_pdb` → 新靶点 PDB（需含目标链，链 ID 与 contig 一致）
2. `contigmap.contigs` → `'<环肽长度范围> <靶点链><起-止>/0'`，例如 `'10-20 B1-150/0'`
3. `ppi.hotspot_res` → 新靶点上的热点残基列表

若要跑**环肽单体**（无靶点），参考
[`repos/RFdiffusion/examples/design_macrocyclic_monomer.sh`](../repos/RFdiffusion/examples/design_macrocyclic_monomer.sh)，
此时无 hotspot ⇒ 会自动使用 `Base_ckpt.pt`（需先 `--all` 下载完整）。

并行加速：可用不同 `--seed`/`output_prefix` 起多个进程；单卡 48 GB 显存下单条仅占少量，
实测可并行数条（每条 ~0.5 min，注意显存与 CPU 预处理好核数）。

---

## 9. 结果归档检查清单

- [x] `outputs/baseline/*.pdb`（10）
- [x] `outputs/baseline/*.trb`（10）
- [x] `outputs/smoke/*.pdb|.trb`（1）
- [x] `outputs/verification.{csv,md,json}`
- [x] `outputs/mpnn/*/seqs/*.fa`（10）
- [x] `outputs/mpnn_tied/*.jsonl`（10）
- [x] `weights/CHECKSUMS.txt`
- [x] `env/environment.yml`、`env/pip-freeze.txt`、`env/system-info.txt`
- [x] `logs/*.log`
- [x] `docs/manifest.json`（全产物 sha256）
- [x] `outputs/templated_cyclic/*.pdb|.trb`（20）
- [x] `outputs/templated_linear/*.pdb|.trb`（20）
- [x] `outputs/templated_stage2/*.pdb`（40，残基名模板化后）
- [x] `outputs/mpnn_fixed_*/seqs/*.fa`（40）
- [x] `outputs/mpnn_fixed_specs/*.jsonl`（40，fixed_positions）
- [x] `outputs/verification_template_{cyclic,linear}.{csv,json,md}`

---

## 10. GGC + 可变长度 + C 模板环肽流程

目标序列形态（链 A，长度 L ∈ [16,25]）：

```text
 G  G  C  [ N 个由 ProteinMPNN 设计的真实氨基酸 ]  C
 1  2  3   4 ............................. L-1     L
           N = L - 4, N ∈ [12,21]
```

### 10.1 为什么不用 partial diffusion（方案 A）

`contigmap.contigs='[16-25 A3-117/0]'` 中的 `16-25` 会在每次 run 内被
`ContigMap.get_sampled_mask` 采样为**单个整数**（[`contigs.py:207-211`](../repos/RFdiffusion/rfdiffusion/contigs.py)），
而 `diffuser.partial_T` 在 [`model_runners.py:341-346`](../repos/RFdiffusion/rfdiffusion/inference/model_runners.py)
硬性断言 `xyz_27.shape[0] == L_mapped` 且 `hal_idx0 == ref_idx0`，
即要求「输入 PDB 残基数 == 本次采样出的输出长度」。可变长度与 partial diffusion 在源码层面互斥；
`contigmap.provide_seq` 同样以等长布尔索引回填 `seq_t`（[`model_runners.py:375-383`](../repos/RFdiffusion/rfdiffusion/inference/model_runners.py)），
也无法承载长度变化。故采用**方案 B**：骨架仍按 `16-25` 自由生成（长度天然合规），
模板身份在序列阶段用「残基名改写 + fixed_positions 冻结」落地。

### 10.2 阶段一：骨架生成（脚本 07）

```bash
bash $ROOT/scripts/07_run_template_baseline.sh cyclic full   # 主模式，20 designs
bash $ROOT/scripts/07_run_template_baseline.sh linear full    # 对照，20 designs
```

关键参数与基线的差异：

| 项 | 基线 04 | 模板流程 07 |
|---|---|---|
| `contigmap.contigs` | `'[12-18 A3-117/0]'` | `'[16-25 A3-117/0]'` |
| `inference.cyclic` | `True` | cyclic 产线 `True` / linear 产线 `False` |
| `inference.cyc_chains` | `'a'` | 同（仅 cyclic） |
| 其余（`diffuser.T=50`、hotspot、`config-name base`） | — | 完全一致 |

`cyclic=True` 作用于**整条链**（[`model_runners.py:296-301`](../repos/RFdiffusion/rfdiffusion/inference/model_runners.py)），
闭合位置 1↔L，无法只闭合 3↔L，因此主模式的环由「肽键首尾闭环」承担，
Cys3–CysL 二硫键作为可选加固。

实测长度分布（各 20 条，全部落在 16–25，超范围 0 条）：

- cyclic：`{16:4, 17:1, 18:2, 19:2, 20:1, 22:5, 23:3, 24:1, 25:1}`
- linear：`{16:2, 17:4, 18:2, 19:3, 20:5, 21:1, 23:1, 25:2}`

### 10.3 阶段二：序列设计（脚本 08）

```bash
NUM_SEQ=8 TEMP=0.1 SEED=37 bash $ROOT/scripts/08_run_proteinmpnn_fixed.sh all
```

为什么必须「先改残基名，再 fixed_positions」：
`--fixed_positions_jsonl` 的语义只是 `fixed_position_mask[...] = 0.0`
（[`protein_mpnn_utils.py:306-311`](../repos/ProteinMPNN/protein_mpnn_utils.py)），
即「该位点不重新采样」，位点身份来自**输入 PDB 已写的内容**。
对全 GLY 骨架加 fixed_positions 只会把 GLY 固定住。所以脚本 08 先把
位置 1、2 改写为 `GLY`，位置 3、L 改写为 `CYS`，再用 fixed_positions 冻结这 4 位。

改名为 CYS 无需补 CB/SG：ProteinMPNN 只解析 `['N','CA','C','O']`
（[`protein_mpnn_utils.py:165`](../repos/ProteinMPNN/protein_mpnn_utils.py)），
Cβ 由 N/CA/C 几何推导（[`protein_mpnn_utils.py:970`](../repos/ProteinMPNN/protein_mpnn_utils.py)）。

`--omit_AAs C`（注意是复数，`type=list`，
[`protein_mpnn_run.py:455`](../repos/ProteinMPNN/protein_mpnn_run.py)）禁止中间段出现游离 Cys，
避免与模板 Cys 竞争成键；固定位点不受影响，因为 `sample()` 中固定位会回填 `S_true`。

与基线 06 的差异：去掉 `--tied_positions_jsonl`（环化改由 Cys 承担），
新增 `--fixed_positions_jsonl` 与 `--omit_AAs C`，输入换成 `outputs/templated_stage2/*.pdb`。

### 10.4 阶段三：校验（脚本 09）

```bash
$PY $ROOT/scripts/09_verify_template_outputs.py \
    --mpnn-root $ROOT/outputs/mpnn_fixed \
    --pdb-root $ROOT/outputs/templated_cyclic \
    --out-prefix $ROOT/outputs/verification_template_cyclic --mode cyclic

$PY $ROOT/scripts/09_verify_template_outputs.py \
    --mpnn-root $ROOT/outputs/mpnn_fixed \
    --pdb-root $ROOT/outputs/templated_linear \
    --out-prefix $ROOT/outputs/verification_template_linear --mode linear
```

校验项分三层：

| 层 | 检查项 | cyclic | linear |
|---|---|---|---|
| FASTA | `starts_with_GGC`、`ends_with_C`、`len_in_16_25`、`mid_len_12_21`、`mid_all_std20`、`mid_has_no_C` | 硬性 | 硬性 |
| PDB | 链 A 长度 16–25、受体链 B = 115、`ring_closure_ok`（CA1–CAL < 5.7 Å） | 硬性 | **仅观测** |
| PDB | `ca_3_to_L`、`disulfide_plausible`（CA3–CAL ≤ 6.5 Å） | 观测 | 观测 |

`linear` 模式刻意不加 `inference.cyclic`，肽链天然开口，CA1–CAL 预期 25–35 Å，
因此 `ring_closure_ok` 不计入失败项，否则 linear 对照永远 0/20。

实测结果：

| 组 | 骨架通过 | 序列通过 | CA1–CAL min/median/max | CA3–CAL min/median/max | disulfide_plausible |
|---|---|---|---|---|---|
| cyclic | 20/20 | 160/160 | 3.73 / 3.78 / 3.81 Å | 5.03 / 7.51 / 10.16 Å | 8/20 |
| linear | 20/20 | 160/160 | 23.70 / 27.91 / 36.81 Å | 20.15 / 25.38 / 33.77 Å | 0/20 |

cyclic 组 CA1–CAL 稳定在 ~3.8 Å（肽键闭环成立）；CA3–CAL 有 8/20 落在 6.5 Å 以内，
对应 Cys3–CysL 的二硫键加固候选。

### 10.5 已知限制

骨架为 poly-Gly 生成，**不含 SG 原子**，故：
`disulfide_plausible` 只是基于 Cα–Cα 的代理指标（真实 Sγ–Sγ ≈ 2.05 Å 无法直接计算），
判为「可行」的条目仍需下游侧链重建（Rosetta / FoldX / PyRosetta）后才能确认二硫键成立。
详见 [`ISSUES.md`](ISSUES.md) 第 18 节。

---

## 11. Phase 3：侧链重建与全原子验证

Phase 2 的结论只到 Cα 代理（`disulfide_plausible`：Cα3–CαL ≤ 6.5 Å）。
Phase 3 补侧链，把二硫键判据下沉到 **Sγ 原子级别**，并给出界面能。

### 11.1 两个后端，物理隔离

| backend | 脚本 | 打分体系 | 需要许可 |
|---|---|---|---|
| `openmm`（默认） | [`14_sidechain_reconstruction_openmm.py`](../scripts/14_sidechain_reconstruction_openmm.py) | amber14-all + GB-Neck2 | **不需要** |
| `rosetta` | [`11_sidechain_reconstruction.py`](../scripts/11_sidechain_reconstruction.py) | ref2015 / cart_bonded | 需要学术 license |

产物**必须**分目录，因为两套力场的数字不可比（[`ISSUES.md`](ISSUES.md) §30）：

```
outputs/fullatom_openmm_cyclic/          # 脚本 14
outputs/fullatom_rosetta_cyclic/         # 脚本 11
outputs/verification_fullatom_openmm_cyclic.{csv,json,md}   # 脚本 12
outputs/verification_fullatom_rosetta_cyclic.{csv,json,md}
```

### 11.2 环境闸门（G1′）

```bash
# 已装好可跳过；重装幂等
bash scripts/15_setup_openmm.sh
cat env/openmm-info.txt
```

自检必须看到 4 项：`openmm` 版本、晶体原子数（1068 → 2126）、
`createSystem` 的 force 数与粒子数、**平台 registered vs loadable 的区分**。
本机结论：CUDA ✗（`CUDA_ERROR_UNSUPPORTED_PTX_VERSION 222`）、
**OpenCL ✓**、CPU ✓、Reference ✓。默认平台是 Reference，
不显式传 `--platform` 会慢一到两个数量级（[`ISSUES.md`](ISSUES.md) §27）。

### 11.3 分档执行（风险前置，别一上来跑全量）

```bash
# ① 单条冒烟（最小可验证单元，约 6 s）
bash scripts/13_run_fullatom_pipeline.sh --stage g3 --backend openmm

# ② 8/20 子集（disulfide_plausible=True 的骨架 × 8 设计 = 64 条）
bash scripts/13_run_fullatom_pipeline.sh --stage subset --backend openmm --shards 4 --fresh

# ③ 全量（cyclic 160 + linear 对照 160）
bash scripts/13_run_fullatom_pipeline.sh --stage full --backend openmm --shards 16 --fresh

# ④ 只重算几何校验，不重跑重建
bash scripts/13_run_fullatom_pipeline.sh --stage verify --backend openmm
```

`--fresh` 会物理清空 `outputs/fullatom_{backend}_{mode}/` 下的
`reconstruction_log.csv` 与 `*.pdb`（带路径前缀强校验）。
不加 `--fresh` 时日志追加写，脚本 12 会按 `(tag, sample)` 去重保留最后一条
（[`ISSUES.md`](ISSUES.md) §31）。

### 11.3′ 为什么必须 `--shards`（不是可选优化）

**单进程跑超过约 49 个 job 必炸**，报 `clCreateContext (-6)`
（`CL_OUT_OF_HOST_MEMORY`）。实测形态：前 49 条 ok，第 50 条起**每一条**都失败，
且失败样本恰好是执行序列尾部的连续区间。这不是结构问题、不是内存不足
（251 GB 机器、119 GB 可用）、也不是句柄耗尽（`ulimit -n` = 1048576）。

根因是 pocl 在**进程生命周期内**累积每个 program 的驱动侧资源，`del Context` 不归还；
每个 job 的拓扑不同，必须新 JIT 编译 kernel，于是每个 job 都留一点残留。
详见 [`ISSUES.md`](ISSUES.md) §32。

`--shards N` 把批次拆成 N 个**独立短进程串行**执行（每个进程只跑 `jobs[i::N]`，
退出即释放驱动侧资源）。**分片是串行的，不是并行**——多个进程抢同一 GPU 的
OpenCL 上下文只会更早撞墙。rosetta 后端无此问题，脚本内部固定单片。

经验值：每片 ≤ 20 个 job 很安全；64 条用 4 片、320 条用 16 片。

### 11.4 常用参数

```bash
--backend openmm|rosetta|both     # both 两套都跑，供对照
--samples 1|all|1,3,5             # 设计编号
--subset disulfide8               # 8 个候选骨架
--limit 1                         # 只跑前 N 条
--platform OpenCL|CPU             # openmm 专属；不传=Reference（慢）
--ss-k / --torsion-k / --bb-k     # 约束力常数
--min-iters / --tol               # 最小化收敛
--no-energy                       # 跳过能量计算（只做几何）
--fresh                           # 清空产物目录
--shards 16                       # 拆成 N 个独立短进程串行（见 11.3′，长批次必开）
```

Rosetta 专属：`--relax-rounds`、`--relax-peptide-bb`（`--shards` 对 rosetta 无效）。

### 11.5 输出列（脚本 12，61 列）

**几何/序列（两后端同口径，脚本 12 从产出的 PDB 独立复算）**

| 列 | 含义 | 判据 |
|---|---|---|
| `sg_sg_dist` | Sγ3–SγL 距离 | ≤ 2.5 Å 成键 |
| `cb_sg_sg_cb` / `..._abs` | CB–SG–SG–CB 二面角 | 60° ≤ \|θ\| ≤ 120° |
| `disulfide_bonded` | 上面两条同时成立 | 布尔 |
| `n_cys_total` / `n_ion_pairs` / `ion_pairs` | 所有 SG 对，查误配 | `n_ion_pairs > 1` ⇒ `extra_ss` |
| `iface_contacts` / `min_iface_dist` / `clash_flag` | 界面**重原子**接触 | `< 2.0 Å` ⇒ clash |
| `seq_match` | PDB 序列 vs FASTA | 必须 True |
| `status_geo` | 综合 | 全 ok 才 0 退出 |

**OpenMM 打分（`scoring_backend=openmm`）**

`cyx_applied`、`n_hg_removed`、`ss_covalent_bond`、`n_atoms_system`、
`n_forces_system`、`e_complex_kj`、`e_peptide_kj`、`e_receptor_kj`、
`dE_interaction_kj`、`dE_interaction_kcal`、`n_atoms_peptide`、
`n_atoms_receptor`、`openmm_platform`、`wall_sec`

**Rosetta 打分（`scoring_backend=rosetta`）**

`total_score`、`fa_rep`、`dslf_fa13`、`dG_separated`、`dSASA`、
`hbonds_int`、`nres_int`

**Phase 2 代理列（只作粗筛参照）**

`p2_ca_1_to_L`、`p2_ca_3_to_L`、`p2_disulfide_plausible`、
`p2_ring_closure_ok`、`p2_plddt_final_mean`

### 11.6 必读口径

- **`dE_interaction` 不是结合自由能**。它是同构象单点能差
  `E_complex − E_peptide − E_receptor`（amber14/GB-Neck2），无熵、无采样。
  只能用于**同一后端内部**的相对排序（[`ISSUES.md`](ISSUES.md) §28）。
- **`dG_separated` 只有 Rosetta 后端才有值**；openmm 行的该列为空，是正确行为。
- **两份报告的数字不可并入同一统计**。脚本 12 的 `summary.backends` 给出各后端行数。
- 受体侧链是**从 7zkr 晶体移植**的，不是 rotamer 采样（[`ISSUES.md`](ISSUES.md) §29）。
- 环化（Cys1–CysL 主链闭合）在本阶段**只做几何测量**，不做共价闭环。

### 11.7 Rosetta 后端（接口已预留，待凭据）

**状态：接口已实现、从未执行。** 阻塞点是拿不到 PyRosetta 学术 license
凭据；`scripts/10_setup_pyrosetta.sh` 与
[`11_sidechain_reconstruction.py`](../scripts/11_sidechain_reconstruction.py)
代码已落地并有 exec 位，但**没有产生过任何 Rosetta 数值**。
本轮全原子结果全部来自 OpenMM（`outputs/fullatom_openmm_{cyclic,linear}/`）。

拿到凭据后的前置条件（幂等）：

```bash
bash scripts/10_setup_pyrosetta.sh                    # 装 PyRosetta，可重复执行
python -c "import pyrosetta; print(pyrosetta.__version__)"   # 必须成功
```

预期命令（**仅示例，本轮未执行**）：

```bash
# bash scripts/13_run_fullatom_pipeline.sh --backend rosetta --mode cyclic \
#   --samples all --shards 16
# bash scripts/13_run_fullatom_pipeline.sh --backend rosetta --mode linear \
#   --samples all --shards 16
```

`--backend rosetta` 的产物落在 `outputs/fullatom_rosetta_<mode>/`，
与 `outputs/fullatom_openmm_<mode>/` **物理隔离**，校验报告同理
（`outputs/verification_fullatom_rosetta_<mode>.{csv,json,md}`）。

| 侧 | 打分列 | 单位 / 含义 |
|---|---|---|
| OpenMM | `dE_interaction_kj` / `dE_interaction_kcal` | kJ/mol、kcal/mol；单构象 GB-Neck2 单点能差，**无** `dG_separated` |
| Rosetta | `dG_separated` / `dSASA` / `hbonds_int` | REU / Å² / 界面氢键数；ref2015 + cart_bonded |

**两套数字不可比：只做并列对照表，不合并进同一统计、不排序、不求均值、
不算相关系数，也不能用 Rosetta 结果反推修正 OpenMM 的候选排名**
（[`ISSUES.md`](ISSUES.md) §30；`dE_interaction` 的定性见 §28，
受体侧链非 rotamer 采样见 §29）。

注意：Rosetta 路线验收时，**G4（Sγ–Sγ + 二面角）与 G5（linear 分离度）
两把闸门仍按同一阈值重跑**，不因换后端而放宽。

### 11.8 校验自查（三步，缺一不可）

```bash
# ① 产物坐标是不是 Å（不是 nm）——量 N–CA，应约 1.46
python - <<'PY'
import numpy as np
p="outputs/fullatom_openmm_cyclic/fullatom_openmm_cyclic_diffused_ggc_cyclic_0_s1.pdb"
d={}
for l in open(p):
    if l.startswith(("ATOM","HETATM")):
        d.setdefault((l[21],l[22:27]),{})[l[12:16].strip()]=np.array(
            [float(l[30:38]),float(l[38:46]),float(l[46:54])])
for k,v in list(d.items())[:1]:
    print(k, "N-CA =", round(float(np.linalg.norm(v["N"]-v["CA"])),3), "A")
PY

# ② 二硫键是否真成立（Sγ 级）
python - <<'PY'
import csv
r=list(csv.DictReader(open("outputs/verification_fullatom_openmm_cyclic.csv")))[0]
print("backend=",r["scoring_backend"],"sg=",r["sg_sg_dist"],
      "dih=",r["cb_sg_sg_cb"],"bonded=",r["disulfide_bonded"],
      "clash=",r["clash_flag"])
PY

# ③ 能量分解是否自洽
python - <<'PY'
import csv
r=list(csv.DictReader(open("outputs/verification_fullatom_openmm_cyclic.csv")))[0]
print(float(r["e_peptide_kj"])+float(r["e_receptor_kj"])+float(r["dE_interaction_kj"]),
      "vs", r["e_complex_kj"])
print("kcal 换算:", round(float(r["dE_interaction_kj"])/4.184,2), "vs", r["dE_interaction_kcal"])
PY
```

三项全对才算产物可信。**脚本 14 自己"看起来都正常"是不够的**——
本轮三个静默缺陷（nm 坐标、CYX 被丢、氢键误判 clash）全部是脚本 12
从产物文件独立复算才暴露的（[`ISSUES.md`](ISSUES.md) §21–§23）。
