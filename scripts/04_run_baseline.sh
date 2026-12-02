#!/usr/bin/env bash
# =============================================================================
# GABARAP 环肽 binder 基线运行脚本
#
# 参数完全照抄仓库示例 examples/design_macrocyclic_binder.sh,
# 仅把 num_designs 与 output_prefix 变为可配置, 便于先冒烟后正式。
#
# 用法:
#   bash scripts/04_run_baseline.sh smoke     # 1 个 design, 验证链路
#   bash scripts/04_run_baseline.sh full      # 10 个 design, 官方基线
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

ROOT="${ROOT}"
REPO=$ROOT/repos/RFdiffusion
PY="${CONDA_BASE}/envs/${CONDA_ENV}/bin/python"
MODE=${1:-smoke}

cd "$REPO" || exit 1

# 示例脚本在 examples/ 目录下以相对路径 './input_pdbs/...' 引用,
# 本脚本从仓库根目录调用, 因此改用绝对路径
PDB="$REPO/examples/input_pdbs/7zkr_GABARAP.pdb"
[ -f "$PDB" ] || { echo "输入 PDB 不存在: $PDB"; exit 3; }

case "$MODE" in
  smoke)
    NUM=1
    PREFIX="$ROOT/outputs/smoke/diffused_binder_cyclic"
    ;;
  full)
    NUM=10
    PREFIX="$ROOT/outputs/baseline/diffused_binder_cyclic2"
    ;;
  *)
    echo "用法: $0 [smoke|full]"; exit 2 ;;
esac

mkdir -p "$(dirname "$PREFIX")"
LOG="$ROOT/logs/${MODE}_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "$ROOT/logs"

echo "== 模式: $MODE  num_designs=$NUM =="
echo "== 输出前缀: $PREFIX =="
echo "== 日志: $LOG =="

# 关键参数逐项对应 examples/design_macrocyclic_binder.sh:
#   --config-name base
#   inference.cyclic=True          环形骨架
#   inference.cyc_chains='a'       新设计链作为环 (索引 a = 第一条新链)
#   'contigmap.contigs=[12-18 A3-117/0]'  12-18 残基环肽 + 靶点链A固定
#   diffuser.T=50
#   ppi.hotspot_res=[A51,A52,A50,A48,A62,A65]  -> 触发 Complex_base_ckpt.pt
"$PY" ./scripts/run_inference.py \
  --config-name base \
  inference.output_prefix="$PREFIX" \
  inference.num_designs="$NUM" \
  'contigmap.contigs=[12-18 A3-117/0]' \
  inference.input_pdb="$PDB" \
  inference.cyclic=True \
  diffuser.T=50 \
  inference.cyc_chains='a' \
  ppi.hotspot_res="['A51','A52','A50','A48','A62','A65']" \
  2>&1 | tee "$LOG"

rc=${PIPESTATUS[0]}
echo "== 退出码: $rc =="
echo "== 产物 =="
ls -l "$(dirname "$PREFIX")" 2>/dev/null
exit $rc
