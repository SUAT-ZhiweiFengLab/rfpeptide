#!/usr/bin/env bash
# =============================================================================
# run_all.sh — RFpeptides GABARAP 环肽 binder 端到端驱动
#
# 阶段（--stage）
#   env      scripts/02_create_env.sh                      建 rfpeptides 环境
#   weights  scripts/03_fetch_weights.sh --all             下载 RFdiffusion 权重
#   phase1   scripts/04_run_baseline.sh full               RFdiffusion 基线（10 骨架）
#            scripts/05_verify_outputs.py                  冒烟/基线产物校验
#            scripts/06_run_proteinmpnn.sh                 每骨架 8 条序列（tied 首尾）
#   phase2   scripts/07_run_template_baseline.sh cyclic full   GGC+N+C 模板骨架
#            scripts/07_run_template_baseline.sh linear full   linear 对照骨架
#            scripts/08_run_proteinmpnn_fixed.sh all           固定 GGC/C 模板位点
#            scripts/09_verify_template_outputs.py cyclic|linear
#   phase3   scripts/15_setup_openmm.sh                    G1′ 环境闸门（四项自检）
#            scripts/13_run_fullatom_pipeline.sh --backend openmm --stage full \
#                        --samples all --shards 16          cyclic 160 + linear 160
#   verify   verify_release.py                             发布包自检
#
# 与任务书的两点口径差异（按 scripts/ 实际接口落地，否则命令无法执行）
#   1. 脚本 13 没有 --mode 开关：mode 由 --stage 决定（g3/subset 只跑 cyclic，
#      full 依次跑 cyclic 与 linear）。默认 --stage 是 subset，所以这里必须显式
#      传 --stage full，才能同时产出 cyclic 与 linear 两个 160 条批次。
#   2. 脚本 04 默认 MODE=smoke（1 个 design），官方基线需要显式传 full（10 个）；
#      脚本 05 的 --dir / --out-prefix 与脚本 09 的 --mpnn-root / --pdb-root /
#      --out-prefix 都是必填参数，必须由本脚本给出。
#
# 用法
#   bash run_all.sh                         # 全流程
#   bash run_all.sh --stage phase3          # 只跑 Phase 3
#   bash run_all.sh --stage verify          # 只做发布自检
#   bash run_all.sh --stage all --dry-run   # 只打印将要执行的命令，退出码 0
#   bash run_all.sh --stage env --yes       # 跳过交互确认
#
# 日志：每阶段写 $ROOT/logs/<stage>_<UTC时间戳>.log，同时 tee 到终端。
# =============================================================================
set -euo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"

# --- 运行参数 ---------------------------------------------------------------
STAGE="all"
DRY_RUN=0
ASSUME_YES=0
TS="$(date -u +%Y%m%dT%H%M%SZ)"
LOG=""
SECONDS=0

usage() {
  sed -n '2,/^set -euo pipefail$/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'
  cat <<'EOF'
可用选项
  --stage <name>   all | env | weights | phase1 | phase2 | phase3 | verify（默认 all）
  --dry-run        只打印将要执行的命令，不执行任何东西，退出码 0
  --yes            跳过交互确认（非交互环境建议带上）
  --help           显示本帮助

环境变量（可覆盖）
  ROOT             仓库根，默认按脚本位置推导
  CONDA_BASE       conda 安装根，默认 ${HOME}/miniforge3
  CONDA_ENV        主环境名，默认 rfpeptides
  CONDA_ENV_FA     全原子后端环境名，默认 rfpeptides_pyrosetta
EOF
}

# --- 参数解析 ---------------------------------------------------------------
while [ $# -gt 0 ]; do
  case "$1" in
    --stage)     STAGE="${2:-}"; shift 2 ;;
    --stage=*)   STAGE="${1#*=}"; shift ;;
    --dry-run)   DRY_RUN=1; shift ;;
    --yes|-y)    ASSUME_YES=1; shift ;;
    --help|-h)   usage; exit 0 ;;
    *) echo "[run_all] 未知参数: $1（用 --help 查看用法）" >&2; exit 2 ;;
  esac
done

case "$STAGE" in
  all|env|weights|phase1|phase2|phase3|verify) ;;
  "") echo "[run_all] --stage 不能为空" >&2; exit 2 ;;
  *)  echo "[run_all] 未知 stage: $STAGE（可选 all|env|weights|phase1|phase2|phase3|verify）" >&2; exit 2 ;;
esac

echo "[run_all] ROOT=${ROOT}"
echo "[run_all] CONDA_BASE=${CONDA_BASE}  CONDA_ENV=${CONDA_ENV}  CONDA_ENV_FA=${CONDA_ENV_FA}"
echo "[run_all] stage=${STAGE}  dry_run=${DRY_RUN}  logdir=${ROOT}/logs"

# --- 命令执行器：dry-run 只打印；真实执行 tee 到阶段日志 --------------------
PY_MAIN="${CONDA_BASE}/envs/${CONDA_ENV}/bin/python"
PY_FA="${CONDA_BASE}/envs/${CONDA_ENV_FA}/bin/python"

run_cmd() {
  if [ "$DRY_RUN" -eq 1 ]; then
    printf '[dry-run] %s\n' "$*"
    return 0
  fi
  printf '[exec] %s\n' "$*"
  # 保持 tee 的同时拿到命令本身退出码
  "$@" 2>&1 | tee -a "$LOG"
  return "${PIPESTATUS[0]}"
}

# --- fail-fast 检查（在真正执行任何阶段之前） -------------------------------
fatal() {
  echo "[run_all] ✗ $*" >&2
  exit 1
}

check_conda() {
  if [ -x "${CONDA_BASE}/bin/conda" ]; then
    echo "[check] conda 可执行：${CONDA_BASE}/bin/conda"
    return 0
  fi
  local msg="未找到可执行的 conda：${CONDA_BASE}/bin/conda
  安装 Miniforge 后重试：
    curl -L -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash /tmp/miniforge.sh -b -p ${CONDA_BASE}
  或显式指定：CONDA_BASE=/your/conda bash run_all.sh --stage ${STAGE}"
  if [ "$DRY_RUN" -eq 1 ]; then
    echo "[dry-run][warn] ${msg}" >&2
    return 0
  fi
  fatal "$msg"
}

check_env() {
  local name="$1" py="$2"
  if [ -x "$py" ]; then
    echo "[check] 环境存在：${name}（${py}）"
    return 0
  fi
  local msg="环境 ${name} 未创建（缺少 ${py}）。请先运行：bash scripts/02_create_env.sh
  （全原子后端环境由 bash scripts/15_setup_openmm.sh 创建）"
  if [ "$DRY_RUN" -eq 1 ]; then
    echo "[dry-run][warn] ${msg}" >&2
    return 0
  fi
  fatal "$msg"
}

check_weights() {
  if [ -f "$ROOT/weights/rfdiffusion/Base_ckpt.pt" ]; then
    echo "[check] RFdiffusion 权重存在：weights/rfdiffusion/Base_ckpt.pt"
    return 0
  fi
  local msg="⚠ 未找到 RFdiffusion 权重（约 480 MB）。请先运行：bash scripts/03_fetch_weights.sh --all"
  if [ "$DRY_RUN" -eq 1 ]; then
    echo "[dry-run][warn] ${msg}" >&2
    echo "[dry-run][warn] 真实执行将 exit 1" >&2
    return 0
  fi
  echo "$msg" >&2
  exit 1
}

check_repo() {
  local path="$1"
  if [ -d "$ROOT/$path" ]; then
    echo "[check] 仓库存在：${path}"
    return 0
  fi
  local msg="缺少 $ROOT/${path}。请按 docs/RUNBOOK.md §2 克隆上游仓库：
    mkdir -p ${ROOT}/repos && cd ${ROOT}/repos
    git clone https://github.com/RosettaCommons/RFdiffusion.git
    git clone https://github.com/dauparas/ProteinMPNN.git"
  if [ "$DRY_RUN" -eq 1 ]; then
    echo "[dry-run][warn] ${msg}" >&2
    return 0
  fi
  fatal "$msg"
}

need_env() {
  case "$1" in
    all|phase1|phase2|weights) return 0 ;;
    *) return 1 ;;
  esac
}

need_fa_env() {
  case "$1" in
    all|phase3) return 0 ;;
    *) return 1 ;;
  esac
}

need_weights() {
  case "$1" in
    all|weights|phase1|phase2) return 0 ;;
    *) return 1 ;;
  esac
}

need_repos() {
  case "$1" in
    all|phase2|phase3) return 0 ;;
    *) return 1 ;;
  esac
}

preflight() {
  echo ""
  echo "== fail-fast 检查（stage=${STAGE}）=="
  check_conda
  if need_env "$STAGE"; then check_env "$CONDA_ENV" "$PY_MAIN"; fi
  if need_fa_env "$STAGE"; then check_env "$CONDA_ENV_FA" "$PY_FA"; fi
  if need_weights "$STAGE"; then check_weights; fi
  if need_repos "$STAGE"; then
    check_repo "repos/RFdiffusion"
    check_repo "repos/ProteinMPNN"
  fi
  if [ "$DRY_RUN" -eq 0 ] && [ "$ASSUME_YES" -eq 0 ]; then
    if [ -t 0 ]; then
      echo ""
      read -r -p "[run_all] 即将执行 stage=${STAGE}，继续？[y/N] " ans
      case "$ans" in
        y|Y|yes|YES) ;;
        *) echo "[run_all] 已取消"; exit 130 ;;
      esac
    fi
  fi
}

# --- 各阶段 ----------------------------------------------------------------
stage_env() {
  run_cmd bash "$ROOT/scripts/02_create_env.sh"
}

stage_weights() {
  run_cmd bash "$ROOT/scripts/03_fetch_weights.sh" --all
}

stage_phase1() {
  run_cmd bash "$ROOT/scripts/04_run_baseline.sh" full || return 1
  run_cmd "$PY_MAIN" "$ROOT/scripts/05_verify_outputs.py" \
    --dir "$ROOT/outputs/baseline" \
    --out-prefix "$ROOT/outputs/verification" || return 1
  run_cmd bash "$ROOT/scripts/06_run_proteinmpnn.sh" || return 1
}

stage_phase2() {
  run_cmd bash "$ROOT/scripts/07_run_template_baseline.sh" cyclic full || return 1
  run_cmd bash "$ROOT/scripts/07_run_template_baseline.sh" linear full || return 1
  run_cmd bash "$ROOT/scripts/08_run_proteinmpnn_fixed.sh" all || return 1
  run_cmd "$PY_MAIN" "$ROOT/scripts/09_verify_template_outputs.py" \
    --mpnn-root "$ROOT/outputs/mpnn_fixed" \
    --pdb-root "$ROOT/outputs/templated_cyclic" \
    --out-prefix "$ROOT/outputs/verification_template_cyclic" \
    --mode cyclic || return 1
  run_cmd "$PY_MAIN" "$ROOT/scripts/09_verify_template_outputs.py" \
    --mpnn-root "$ROOT/outputs/mpnn_fixed" \
    --pdb-root "$ROOT/outputs/templated_linear" \
    --out-prefix "$ROOT/outputs/verification_template_linear" \
    --mode linear || return 1
}

stage_phase3() {
  # G1′ 闸门：OpenMM/pdbfixer 四项自检，失败即停
  run_cmd bash "$ROOT/scripts/15_setup_openmm.sh" || return 1
  # --stage full = cyclic 160 -> 校验 -> linear 160 -> 校验
  # --shards 16 规避单进程 OpenCL 上下文累积（ISSUES §32）
  run_cmd bash "$ROOT/scripts/13_run_fullatom_pipeline.sh" \
    --backend openmm \
    --stage full \
    --samples all \
    --shards 16 || return 1
}

stage_verify() {
  run_cmd python3 "$ROOT/verify_release.py" || return 1
}

run_stage() {
  local name="$1"
  LOG="$ROOT/logs/${name}_${TS}.log"
  if [ "$DRY_RUN" -eq 0 ]; then
    mkdir -p "$ROOT/logs"
  fi
  echo ""
  echo "================================================================"
  echo "[run_all] stage=${name}  log=${LOG}"
  echo "================================================================"
  SECONDS=0
  local rc=0
  "stage_${name}" || rc=$?
  local elapsed=$SECONDS
  if [ "$rc" -eq 0 ]; then
    echo "[run_all] ✔ ${name} OK（耗时 ${elapsed}s）"
  else
    echo "[run_all] ✘ ${name} FAILED（rc=${rc}，耗时 ${elapsed}s）" >&2
    exit "$rc"
  fi
}

preflight

case "$STAGE" in
  all)    run_stage env; run_stage weights; run_stage phase1; run_stage phase2; run_stage phase3; run_stage verify ;;
  *)      run_stage "$STAGE" ;;
esac

if [ "$DRY_RUN" -eq 1 ]; then
  echo ""
  echo "[run_all] dry-run 完成：以上命令均未执行（exit 0）"
fi
exit 0
