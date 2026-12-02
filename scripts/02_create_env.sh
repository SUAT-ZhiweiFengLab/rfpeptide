#!/usr/bin/env bash
# =============================================================================
# RFpeptides 环境构建脚本
#
# 设计要点:
#   1. 不使用仓库自带 env/SE3nv.yml (pytorch 1.9 + cudatoolkit 11.1)
#      -> 该组合不支持 Ada 架构 (RTX 5880 Ada / sm_89), 且 cu111 wheel 已不可用
#   2. 使用 conda-forge 的 pytorch 2.3.1 cuda120 + dgl 2.3.0 cuda120 组合
#      -> dgl 2.3.0 精确 pin pytorch >=2.3.1,<2.3.2, 故 torch 必须为 2.3.1
#   3. 官方 conda 源 (conda.anaconda.org / repo.anaconda.com) 在本机被封,
#      全部走 NJU 镜像 (USTC 会 302 到 NJU)
#   4. python 3.9 (dgl cuda120 提供 py39 构建, 且贴近仓库原始 3.9)
#
# 用法: bash scripts/02_create_env.sh
# =============================================================================
set -euo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

CONDA=${CONDA_BASE}/bin/conda
ENV_NAME="${CONDA_ENV}"
ROOT="${ROOT}"
REPO=$ROOT/repos/RFdiffusion

# conda-forge 的 pytorch cuda120 构建已自带完整 CUDA 运行时依赖
# (cuda-cudart / cudnn / libcublas / libcusparse / libmagma / nccl 等),
# 无需额外 nvidia 频道 (该频道在 NJU 镜像不存在, 403/404)。
# 因此统一走 conda-forge 单频道, 并开启 strict 优先级避免混入 defaults。
FORGE=https://mirrors.nju.edu.cn/anaconda/cloud/conda-forge

echo "== [1/5] 清理可能存在的残缺环境 =="
if [ -d ${CONDA_BASE}/envs/$ENV_NAME ]; then
    echo "  已存在同名环境, 先删除"
    $CONDA env remove -n $ENV_NAME -y || rm -rf ${CONDA_BASE}/envs/$ENV_NAME
fi

echo "== [2/5] 创建 python 3.9 基础环境 =="
$CONDA create -y -n $ENV_NAME \
    --override-channels \
    -c "$FORGE" \
    python=3.9 pip

PY="${CONDA_BASE}/envs/$ENV_NAME/bin/python"
$PY -V

echo "== [3/5] 安装 pytorch 2.3.1 (cuda120) =="
# 显式指定 build string, 保证拿到 cuda120 变体而非 cpu 变体
$CONDA install -y -n $ENV_NAME \
    --override-channels \
    -c "$FORGE" \
    "pytorch=2.3.1=cuda120_py39*"

echo "== [4/5] 安装 dgl 2.3.0 (cuda120) =="
# dgl 2.3.0 cuda120 构建精确依赖 pytorch >=2.3.1,<2.3.2
$CONDA install -y -n $ENV_NAME \
    --override-channels \
    -c "$FORGE" \
    "dgl=2.3.0=cuda120*"

echo "== [5/5] pip 依赖 =="
# torchdata 必须钉在 0.7.1:
#   conda-forge 的 dgl 2.3.0 会带入 torchdata 0.11.0, 而 0.11 已移除
#   `torchdata.datapipes.iter.IterDataPipe`, dgl 的 graphbolt/base.py 依赖它,
#   导致 `import dgl` 报 ModuleNotFoundError: No module named 'torchdata.datapipes'
# pypi 主源在本机可通, 但 torchdata 0.7.1 的 wheel 从 USTC 跳转到 tuna 会 403,
# 因此准备 aliyun 作为回退源。
PIP_PRIMARY="https://pypi.org/simple"
PIP_FALLBACK="https://mirrors.aliyun.com/pypi/simple/"
# pyrsistent 是 rfdiffusion/inference/symmetry.py 的必需依赖
# (仓库 env/SE3nv.yml 的 pip 段中声明), 缺失会导致
# ModuleNotFoundError: No module named 'pyrsistent' 而无法启动推理
PIP_PKGS=(
    "numpy<2"
    "e3nn==0.3.3"
    "hydra-core==1.3.2"
    "omegaconf==2.3.0"
    "opt_einsum"
    "decorator==5.1.1"
    "pynvml"
    "scipy"
    "networkx"
    "psutil"
    "tqdm"
    "requests"
    "pyrsistent"
)
$PY -m pip install --no-cache-dir -i "$PIP_PRIMARY" "${PIP_PKGS[@]}" \
  || $PY -m pip install --no-cache-dir -i "$PIP_FALLBACK" --trusted-host mirrors.aliyun.com "${PIP_PKGS[@]}"

# torchdata 单独安装 + 回退, 便于定位失败原因
$PY -m pip install --no-cache-dir -i "$PIP_PRIMARY" "torchdata==0.7.1" \
  || $PY -m pip install --no-cache-dir -i "$PIP_FALLBACK" --trusted-host mirrors.aliyun.com "torchdata==0.7.1"

echo "== 依赖自检 =="
$PY - <<'PY'
import torch, numpy, dgl, e3nn, hydra, omegaconf
print(f"python      {__import__('sys').version.split()[0]}")
print(f"torch       {torch.__version__}  cuda={torch.version.cuda}  avail={torch.cuda.is_available()}")
if torch.cuda.is_available():
    print(f"device      {torch.cuda.get_device_name(0)}  cap={torch.cuda.get_device_capability(0)}")
    a = torch.randn(64, 64, device='cuda')
    print(f"gpu matmul  ok  sum={(a @ a).sum().item():.4f}")
print(f"dgl         {dgl.__version__}")
print(f"e3nn        {e3nn.__version__}")
print(f"numpy       {numpy.__version__}")
print(f"hydra       {hydra.__version__}")
print(f"omegaconf   {omegaconf.__version__}")
PY

echo
echo "环境创建完成: ${CONDA_BASE}/envs/$ENV_NAME"
echo "激活: source ${CONDA_BASE}/etc/profile.d/conda.sh && conda activate $ENV_NAME"
