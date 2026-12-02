# QUICKSTART — 两条上手路径

本仓库提供两条独立路径。**路径 A 无需 GPU、无需下载权重**，适合审稿人与访客快速审阅；**路径 B 需要 GPU**，用于完整复现。

---

## 路径 A：只看结果（无需 GPU）

目标：在几分钟内浏览流水线产出了什么、关键数字是什么、代表结构长什么样。

1. 阅读 [`README.md`](README.md) 的「技术栈澄清」「关键结果」「能做什么 / 不能做什么」「三条口径」四节。
2. 打开 `results/`（结果文件在后续子任务填充；本段先看 `docs/` 与 `examples/`）：
   - `docs/PHASE3_SUMMARY.md` — 三阶段结果总览与口径
   - `environment/` — 环境与软件版本快照
   - `logs`/`manifest` 类事实记录见 `docs/manifest.json`
3. 用 PyMOL / ChimeraX 打开 [`examples/structures/`](examples/structures/) 中的 6 个代表 PDB：
   - `diffused_ggc_cyclic_0.pdb` — Phase2 骨架（poly-Gly）
   - `fullatom_openmm_cyclic_diffused_ggc_cyclic_0_s1.pdb` — 全原子成键成功
   - `fullatom_openmm_cyclic_diffused_ggc_cyclic_8_s3.pdb` — A_best 候选
   - `fullatom_openmm_cyclic_diffused_ggc_cyclic_7_s1.pdb` — 失败案例（D_rejected）
   - `fullatom_openmm_linear_diffused_ggc_linear_0_s1.pdb` — 线性对照（无二硫键）
   - 说明详见 [`examples/structures/README.md`](examples/structures/README.md)
4. 想快速量二硫键？在 PyMOL 中选 CYS 的 `SG` 原子，用 `distance` 量 Sγ–Sγ，成键成功者应在 ~2.0–2.5 Å。

> 路径 A 不需要安装任何软件，也**不需要下载权重**。

---

## 路径 B：完整复现（需要 GPU）

### 硬件要求（重要）

- **GPU**：源环境实测 **A100 / H100 + CUDA 12.x**。RFdiffusion 与 ProteinMPNN 两段必须 GPU。
- **OpenMM 段**：可在 **CPU** 上运行（`--platform CPU` 或 `Reference`），但会**显著变慢**；大批量（160+ 条）建议上 GPU。
- 无 GPU 时请仅走路径 A。

### 前置约定（所有命令在 release 目录直接执行）

以下命令假定 `ROOT` 由脚本自动推导为 release 根；若你换了机器/路径，可显式覆盖：

```bash
export ROOT="$(cd "$(dirname "$0")" && pwd)"   # 或手动 export ROOT=/path/to/rfpeptides-release
export CONDA_BASE="${HOME}/miniforge3"          # conda 安装根
export CONDA_ENV="rfpeptides"                   # 主环境名
export CONDA_ENV_FA="rfpeptides_pyrosetta"      # 全原子后端环境名
```

### 1 → 7 步

```bash
# 1) 创建主环境（RFdiffusion + ProteinMPNN 依赖：py3.9 / torch 2.3.1 cuda120 / dgl 2.3.0）
bash scripts/02_create_env.sh

# 2) 拉取上游仓库（repos/ 不随包分发；按锁定 commit checkout）
#    见 docs/ENVIRONMENT.md「repos 获取」与 scripts/03_fetch_weights.sh 头部说明
#    RFdiffusion  commit 3ecb01f2423e90ed524a70a1bcf02a2a249a64ac
#    ProteinMPNN  commit 8907e6671bfbfc92303b5f79c4b5e6ce47cdef57

# 3) 下载预训练权重（按 weights/CHECKSUMS.txt 校验；体积约 480 MB）
bash scripts/03_fetch_weights.sh            # 默认只下 Complex；--all 一并下 Base

# 4) 扩散生成骨架（Phase 2；cyclic 与 linear 两条产线）
bash scripts/07_run_template_baseline.sh cyclic smoke   # 先 1 条冒烟
bash scripts/07_run_template_baseline.sh cyclic full    # 20 条
bash scripts/07_run_template_baseline.sh linear full    # 线性对照

# 5) ProteinMPNN 序列设计（Phase 2；骨架固定位点）
bash scripts/08_run_proteinmpnn_fixed.sh

# 6) 准备全原子后端环境（OpenMM，另一环境 rfpeptides_pyrosetta）
bash scripts/15_setup_openmm.sh

# 7) 全原子重建 + 几何校验（Phase 3；openmm 后端）
bash scripts/13_run_fullatom_pipeline.sh --stage full --backend openmm --shards 16
python scripts/12_verify_fullatom_outputs.py --mode cyclic
python scripts/12_verify_fullatom_outputs.py --mode linear
```

> 说明：
> - `--shards 16` **必须**开启：单进程长批次在 ~49 个 job 处会抛 `clCreateContext(-6)`（见 TROUBLESHOOTING #1 / ISSUES §32）。
> - 复现可交换的数字须固定 `--fix-seed 20241127 --fix-platform Reference`（见 TROUBLESHOOTING #2 / ISSUES §33-C）。
> - 步骤 6 的 `15_setup_openmm.sh` 装进 `rfpeptides_pyrosetta`（与 PyRosetta 共用），不污染主环境 `rfpeptides`。

---

## 换机清单（最小改动）

| 变量 | 含义 | 默认 |
|---|---|---|
| `ROOT` | release 仓库根 | 按脚本位置推导 `scripts/../` |
| `CONDA_BASE` | conda 安装根 | `${HOME}/miniforge3` |
| `CONDA_ENV` | 主环境名 | `rfpeptides` |
| `CONDA_ENV_FA` | 全原子后端环境名 | `rfpeptides_pyrosetta` |

只需用环境变量覆盖即可，**无需修改任何脚本内路径**。
