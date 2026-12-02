# RFpeptides 环境配置文档

> 本文件为 release 副本；路径已参数化，`<REPO_ROOT>` 指仓库根目录，`$CONDA_BASE` 指 conda 安装根。

> 目标：在 Linux 服务器上构建可运行的 RFpeptides 环境（RFdiffusion `rfpeptides` 分支 + ProteinMPNN），
> 复现官方 `examples/design_macrocyclic_binder.sh`（GABARAP 环肽 binder）示例。
>
> 论文：Rettie et al., *Nature Chemical Biology*, 2025, DOI [10.1038/s41589-025-01929-w](https://doi.org/10.1038/s41589-025-01929-w)

---

## 1. 硬件与系统基线

采集时间 `2026-11-14T22:04:10+08:00`，原始快照见 [`env/system-info.txt`](../env/system-info.txt)。

| 项目 | 实测值 |
|---|---|
| 操作系统 | Ubuntu 24.04.4 LTS，内核 `6.14.0-27-generic` |
| GPU | **NVIDIA RTX 5880 Ada Generation**，49140 MiB，compute capability **8.9 (sm_89)** |
| 驱动 | `580.173.02`（驱动可支持的 CUDA 上限 13.0） |
| 系统 nvcc | CUDA 12.0（`V12.0.140`） |
| CPU / 内存 | 48 核 / 251 GiB（当时可用 162 GiB），Swap 15 GiB |
| 磁盘 | `/dev/nvme1n1p2` 3.6T，已用 93%，剩余 275G |
| 编译/工具 | gcc 11.5.0，git 2.43.0，wget 1.21.4，curl 8.5.0，aria2c（用于权重下载） |
| conda | `$CONDA_BASE`（conda 26.1.0），另有 miniconda3 |

> 说明：任务最初描述为 A100/H100，实测为 **RTX 5880 Ada（sm_89）**。这一差异直接决定了后续不能用仓库自带的
> `env/SE3nv.yml`（见 §3.1），必须走 CUDA 12 构建。

### 1.1 既有 conda 环境（构建前勘察）

`<REPO_ROOT>` 下已存在多个环境，均非本项目所需，故新建独立环境 `rfpeptides` 避免污染：

```
base            $CONDA_BASE
esmfold2        $CONDA_BASE/envs/esmfold2
gpcrdesign      $CONDA_BASE/envs/gpcrdesign
helixfold3      $CONDA_BASE/envs/helixfold3
openfold_env    $CONDA_BASE/envs/openfold_env
lung_env        $CONDA_BASE_miniconda/envs/lung_env
```

---

## 2. 代码仓库

| 仓库 | 分支 / commit | 路径 |
|---|---|---|
| RFdiffusion | branch `rfpeptides`，`3ecb01f2423e90ed524a70a1bcf02a2a249a64ac` | [`repos/RFdiffusion`](../repos/RFdiffusion) |
| ProteinMPNN | `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57` | [`repos/ProteinMPNN`](../repos/ProteinMPNN) |

克隆命令：

```bash
git clone -b rfpeptides https://github.com/RosettaCommons/RFdiffusion.git repos/RFdiffusion
git clone https://github.com/dauparas/ProteinMPNN.git repos/ProteinMPNN
```

关键示例脚本：[`repos/RFdiffusion/examples/design_macrocyclic_binder.sh`](../repos/RFdiffusion/examples/design_macrocyclic_binder.sh)，
输入结构 [`repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb`](../repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb)。

---

## 3. 环境构建决策

构建脚本：[`scripts/02_create_env.sh`](../scripts/02_create_env.sh)（可重复执行，会先删除同名环境）。

### 3.1 为什么放弃仓库自带的 `env/SE3nv.yml`

仓库 `env/SE3nv.yml` 固定 `pytorch 1.9 + cudatoolkit 11.1`：

- cu111 wheel **不支持 Ada 架构（sm_89）**，运行时会报 `no kernel image is available for execution on the device`；
- `cudatoolkit=11.1` 在新驱动 + 新 conda 上已难以解析安装；
- 官方 conda 源（`conda.anaconda.org` / `repo.anaconda.com`）在本机网络下不可用。

### 3.2 最终选型（依赖三角）

```
conda-forge: pytorch=2.3.1=cuda120_py39*   （自带完整 CUDA 12 运行时依赖）
conda-forge: dgl=2.3.0=cuda120*            （精确 pin pytorch >=2.3.1,<2.3.2）
pip:         torchdata==0.7.1              （dgl graphbolt 依赖 torchdata.datapipes）
pip:         e3nn==0.3.3 | numpy<2 | hydra-core==1.3.2 | omegaconf==2.3.0 | pyrsistent ...
```

- **pytorch 2.3.1 (cuda120)**：conda-forge 的 cuda120 构建把 `cuda-cudart / cudnn / libcublas / libcusparse /
  libmagma / nccl` 全部作为 conda 依赖内联，**不需要** `nvidia` 频道（NJU 镜像上该频道 403/404）。
- **dgl 2.3.0 (cuda120)**：其依赖声明为 `pytorch >=2.3.1,<2.3.2`，这是把 pytorch 钉在 2.3.1 的**唯一原因**。
- **torchdata==0.7.1**：conda-forge 的 dgl 2.3.0 会带出 torchdata 0.11.0，而 0.11.0 已移除
  `torchdata.datapipes.iter.IterDataPipe`，`import dgl` 会直接 `ModuleNotFoundError: No module named 'torchdata.datapipes'`。
- **pyrsistent**：`rfdiffusion/inference/symmetry.py` 顶层 import，缺失则推理无法启动。
- **python 3.9**：dgl cuda120 提供 py39 构建，且贴近仓库原始 3.9。

### 3.3 镜像与网络

| 用途 | 地址 | 是否可用 |
|---|---|---|
| conda-forge | `https://mirrors.nju.edu.cn/anaconda/cloud/conda-forge` | ✅ 主用 |
| conda-forge（USTC） | `https://mirrors.ustc.edu.cn/...` | ⚠️ 部分 302 跳转到 NJU |
| conda 官方 | `conda.anaconda.org` / `repo.anaconda.com` | ❌ 不可用 |
| dgl 官方 wheel | `data.dgl.ai` | ❌ 不可用 |
| PyPI | `https://pypi.org/simple` | ✅ 主用 |
| PyPI（aliyun） | `https://mirrors.aliyun.com/pypi/simple/` | ✅ 回退用（USTC 部分 wheel 403） |

> 系统 `~/.condarc` 里已配置 USTC 频道；构建脚本用 `--override-channels -c <NJU>` 显式覆盖，避免混入 defaults 造成
> 依赖解析冲突（脚本同时强调单频道 strict 优先级）。

---

## 4. 已安装依赖版本（实测，`pip-freeze` 摘要）

全部冻结清单：[`env/pip-freeze.txt`](../env/pip-freeze.txt)（218 行）；conda 导出：[`env/environment.yml`](../env/environment.yml)。

### 4.1 核心

| 包 | 版本 | 说明 |
|---|---|---|
| python | **3.9.23** | conda |
| torch | **2.3.1.post300** | `torch.version.cuda = 12.0`，`cuda.is_available() = True` |
| dgl | **2.3.0** | cuda120 构建 |
| numpy | **1.26.4** | `<2` 约束（避免 ABI 破坏） |
| e3nn | **0.3.3** | SE(3) 等变层 |
| torchdata | **0.7.1** | 必须钉版本，见 §3.2 |
| hydra-core | **1.3.2** | 配置系统 |
| omegaconf | **2.3.0** | 配置系统 |
| pyrsistent | **0.20.0** | `rfdiffusion/inference/symmetry.py` 依赖 |

### 4.2 其它

| 包 | 版本 |
|---|---|
| scipy | 1.13.1 |
| networkx | 3.2.1 |
| pynvml | 13.0.1（torch 提示建议改 nvidia-ml-py，仅 FutureWarning） |
| psutil | 7.0.0 |
| tqdm | 4.67.1 |
| decorator | 5.1.1 |
| opt-einsum | 3.4.0 |
| se3-transformer | 1.0.0（editable） |
| rfdiffusion | 1.1.0（editable） |

### 4.3 GPU 自检结果

```
python       3.9.23
torch        2.3.1.post300  cuda=12.0  avail=True
device       NVIDIA RTX 5880 Ada Generation  cap=(8, 9)
dgl          2.3.0
e3nn         0.3.3
numpy        1.26.4
hydra        1.3.2
omegaconf    2.3.0
```

另外做了一次**全量导入预检**（10 个三方库 + 7 个 `rfdiffusion` 子模块）全部通过，用于在花时间跑推理前排除缺件风险。

---

## 5. 预训练权重

下载脚本：[`scripts/03_fetch_weights.sh`](../scripts/03_fetch_weights.sh)；校验清单：[`weights/CHECKSUMS.txt`](../weights/CHECKSUMS.txt)。

### 5.1 只需要 `Complex_base_ckpt.pt`

依据 [`repos/RFdiffusion/rfdiffusion/inference/model_runners.py:84-86`](../repos/RFdiffusion/rfdiffusion/inference/model_runners.py:84)：
当 `ppi.hotspot_res is not None` 且 `scaffoldguided is False` 时，自动选择 `Complex_base_ckpt.pt`。
官方示例确实设置了 6 个 hotspot，因此**本例不需要 `Base_ckpt.pt`**（脚本用 `--all` 才会一并下载）。

### 5.2 实测清单

| 文件 | 字节数 | md5 | sha256 |
|---|---|---|---|
| `Complex_base_ckpt.pt` | **483,619,179** | `7a5d99f3c8bede52d9240f79a99bc30b` | `76e4e260aefee3b582bd76b77ab95d2592e64f00c51bf344968ab9239f3250bc` |
| `Base_ckpt.pt`（可选） | 18,589,167（**不完整**，仅作占位） | `be5412c3e83f08997d4ddcc0a5fd88d2` | `90f257bd0ac759cf8a4d742160e1409adef8a517576fc788c80f16f4e8ff4901` |

> `Complex_base_ckpt.pt` 与预期字节数**完全一致**（483,619,179），说明下载完整。
> `Base_ckpt.pt` 当年只下到 18.5 MB 就被主动停止（本例不需要），若将来要做非 hotspot 设计，
> 需用 `bash scripts/03_fetch_weights.sh --all` 重新下载到 483,616,107 字节，否则校验会失败。

### 5.3 目录布局与软链

权重统一存放在项目内 `weights/rfdiffusion/`，再以符号链接挂到仓库期望的位置：

```bash
repos/RFdiffusion/models/Complex_base_ckpt.pt -> <REPO_ROOT>/weights/rfdiffusion/Complex_base_ckpt.pt
repos/RFdiffusion/models/Base_ckpt.pt          -> <REPO_ROOT>/weights/rfdiffusion/Base_ckpt.pt
```

这样权重与代码解耦，重建仓库不会丢权重。

### 5.4 权重结构验证（CPU 侧）

以 `torch.load(..., map_location='cpu')` 检查：

- 顶层键：`model_state_dict`、`final_state_dict`、`config_dict`
- `model_state_dict` 张量数：**5998**，元素总数 **59,808,430**（≈5980 万参数）
- 参数名前缀分布：`simulator` 5880、`templ_emb` 86、`recycle` 8、`latent_emb` 7、`exp_pred` 6、`c6d_pred` 4、`full_emb` 3、`aa_pred` 2、`lddt_pred` 2

### 5.5 ProteinMPNN 权重

**无需额外下载**，仓库内置 11 个 `.pt`：

- `vanilla_model_weights/`：`v_48_002.pt`、`v_48_010.pt`、`v_48_020.pt`、`v_48_030.pt`
- `soluble_model_weights/`：同上 4 个 + `excluded_PDBs.csv`
- `ca_model_weights/`：3 个（CA-only 模型）

每个权重 6,681,301 字节。本项目使用 `soluble_model_weights/v_48_020.pt`。

---

## 6. 激活与自检

```bash
source $CONDA_BASE/etc/profile.d/conda.sh
conda activate rfpeptides

python -c "import torch,dgl,e3nn;print(torch.__version__, dgl.__version__, e3nn.__version__, torch.cuda.is_available())"
# 期望: 2.3.1.post300 2.3.0 0.3.3 True
```

不激活环境时，直接用绝对路径解释器亦可（所有脚本采用此方式，避免依赖 shell 状态）：

```
$CONDA_BASE/envs/rfpeptides/bin/python
```

---

## 7. 目录结构

```
rfpeptides-baseline/
├── docs/                     # 本文档、RUNBOOK.md、ISSUES.md
├── env/                      # environment.yml / pip-freeze.txt / system-info.txt
├── logs/                     # 推理与验证日志
├── outputs/
│   ├── baseline/             # 10 条环肽骨架 .pdb + .trb（+ traj/）
│   ├── smoke/                # 冒烟测试 1 条
│   ├── mpnn/<design>/seqs/   # ProteinMPNN 序列设计结果 .fa
│   ├── mpnn_tied/            # 环化首尾 tied 的 jsonl 规格
│   └── verification.{csv,md,json}
├── repos/
│   ├── RFdiffusion/          # rfpeptides 分支
│   └── ProteinMPNN/
├── runs/                     # 预留
├── scripts/                  # 02~06 全部可重跑脚本
└── weights/
    ├── rfdiffusion/          # 预训练权重
    └── CHECKSUMS.txt
```

占用（`du -sh`）：`weights` 480M、`repos` 210M、`outputs` 74M、`logs` 376K。
