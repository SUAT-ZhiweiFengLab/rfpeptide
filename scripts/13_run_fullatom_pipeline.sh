#!/usr/bin/env bash
# =============================================================================
# 13_run_fullatom_pipeline.sh — Phase 3 驱动：重建 -> 校验 -> 汇总
#
# 后端
#   --backend openmm    脚本 14（OpenMM/amber14-GBN2，无需许可）—— 默认
#   --backend rosetta   脚本 11（PyRosetta，需要学术 license）
#   --backend both      两套都跑，产物分目录，供后续对照
#
# 输出目录按后端拆分，绝不混放：
#   outputs/fullatom_{backend}_{mode}/reconstruction_log.csv
#   outputs/verification_fullatom_{backend}_{mode}.{csv,json,md}
# 两套力场的能量没有任何可比性（amber14/GB-Neck2 vs ref2015/cart_bonded），
# 混在一个目录里会让下游脚本 12 无从判断某行能量来自哪里。
#
# 分档执行，风险前置：
#   stage=g3      单条冒烟（cyclic_0 s1）—— 最小可验证单元
#   stage=subset  8/20 子集（disulfide_plausible=True 的骨架 × 8 设计 = 64）
#   stage=full    cyclic 全量 160 + linear 对照 160
#   stage=verify  只跑脚本 12 的几何校验（不重跑重建）
#   stage=all     g3 -> subset -> full -> verify
#
# 每个 design 独立失败不影响整批（--continue-on-error 默认开），但本脚本会
# 统计【本次新增行】里的 error 数，>0 时以非 0 退出，避免"静默失败"。
# 注意：日志是追加写的，因此错误统计必须带行偏移，否则历史错误会一直累加。
#
# 用法
#   bash scripts/13_run_fullatom_pipeline.sh --stage g3
#   bash scripts/13_run_fullatom_pipeline.sh --stage subset --backend openmm
#   bash scripts/13_run_fullatom_pipeline.sh --stage full --backend both
#   bash scripts/13_run_fullatom_pipeline.sh --stage all --relax-rounds 3 --backend rosetta
#   bash scripts/13_run_fullatom_pipeline.sh --stage g3 --platform CPU
#   bash scripts/13_run_fullatom_pipeline.sh --stage subset --fresh
#   bash scripts/13_run_fullatom_pipeline.sh --stage full --shards 8
#
# --shards N（仅 openmm 后端有意义）：把一个长批次切成 N 个**独立短进程**串行跑。
#   原因见 ISSUES §32：单个 Python 进程内反复创建 OpenCL Context 会在第 ~49 个
#   job 处抛 clCreateContext(-6)（CL_OUT_OF_HOST_MEMORY），属驱动侧累积，与内存/句柄无关。
#   每个分片进程只处理 batch[i::N]，各进程独立退出即释放驱动侧上下文。
#   full 档 320 个 job 必须开分片；g3(1 条)/subset(64 条) 也建议开。
#   分片进程串行执行（不并行），避免多个进程同时抢同一 GPU 的 OpenCL 上下文。
#
# --fresh：重建前先清空本次要写的产物（reconstruction_log.csv + 该目录下的 PDB）。
#   reconstruction_log.csv 是**追加写**的，同一条 (tag,sample) 重跑一次就多一行。
#   脚本 12 已按 (tag,sample) 去重（保留最后一条），所以历史残留不会污染校验结果；
#   但"从零复现"或"换参数前后对比"时仍需要物理清空，避免新旧产物混在一个目录里。
#   只删 outputs/fullatom_{backend}_{mode}/ 内部，且删前强校验路径前缀，不会误删别处。
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

# 环境隔离关键项：本机 PYTHONPATH 全局指向 /opt/ros/jazzy/lib/python3.12/site-packages，
# 它排在 sys.path 前端，会遮蔽本环境（3.10）的包并让 pip 看到外部 launch-ros 依赖。
# 导入 openmm / pyrosetta 前必须摘掉，否则失败形态极隐蔽（表现为莫名其妙的 ImportError）。
if [ -n "${PYTHONPATH:-}" ]; then
  echo "[warn] 检测到外部 PYTHONPATH，已在本次运行中屏蔽: ${PYTHONPATH}" >&2
  export PYTHONPATH_SAVED_BY_13="${PYTHONPATH}"
  unset PYTHONPATH
fi
export PYTHONNOUSERSITE=1

ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ROOT="${CONDA_ROOT:-${CONDA_BASE}}"
ENV_NAME="${ENV_NAME:-${CONDA_ENV_FA}}"
PY="${CONDA_ROOT}/envs/${ENV_NAME}/bin/python"
LOGDIR="${ROOT}/logs"
mkdir -p "$LOGDIR"

BACKEND="openmm"
STAGE="subset"
SAMPLES=""
SUBSET=""
LIMIT=""
RELAX_ROUNDS="2"
PEBB=""
PLATFORM=""
NO_ENERGY=""
FRESH=""
SHARDS="1"
OPENMM_KV=()

while [ $# -gt 0 ]; do
  case "$1" in
    --backend) BACKEND="$2"; shift 2 ;;
    --backend=*) BACKEND="${1#*=}"; shift ;;
    --stage) STAGE="$2"; shift 2 ;;
    --stage=*) STAGE="${1#*=}"; shift ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --samples=*) SAMPLES="${1#*=}"; shift ;;
    --subset) SUBSET="$2"; shift 2 ;;
    --subset=*) SUBSET="${1#*=}"; shift ;;
    --limit) LIMIT="$2"; shift 2 ;;
    --limit=*) LIMIT="${1#*=}"; shift ;;
    --relax-rounds) RELAX_ROUNDS="$2"; shift 2 ;;
    --relax-rounds=*) RELAX_ROUNDS="${1#*=}"; shift ;;
    --relax-peptide-bb) PEBB="--relax-peptide-bb"; shift ;;
    --platform) PLATFORM="$2"; shift 2 ;;
    --platform=*) PLATFORM="${1#*=}"; shift ;;
    --ss-k) OPENMM_KV+=(--ss-k "$2"); shift 2 ;;
    --torsion-k) OPENMM_KV+=(--torsion-k "$2"); shift 2 ;;
    --bb-k) OPENMM_KV+=(--bb-k "$2"); shift 2 ;;
    --min-iters) OPENMM_KV+=(--min-iters "$2"); shift 2 ;;
    --tol) OPENMM_KV+=(--tol "$2"); shift 2 ;;
    --no-energy) NO_ENERGY="--no-energy"; shift ;;
    --fresh) FRESH=1; shift ;;
    --shards) SHARDS="$2"; shift 2 ;;
    --shards=*) SHARDS="${1#*=}"; shift ;;
    -h|--help)
      # 帮助区间自动跟随头部注释，避免每次改注释都要同步改行号
      _hdr_end=$(($(grep -n '^set -uo pipefail' "${BASH_SOURCE[0]}" | head -1 | cut -d: -f1) - 2))
      sed -n "2,${_hdr_end}p" "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "未知参数: $1" >&2; exit 2 ;;
  esac
done

case "$BACKEND" in
  openmm)  BACKENDS=(openmm) ;;
  rosetta) BACKENDS=(rosetta) ;;
  both)    BACKENDS=(openmm rosetta) ;;
  *) echo "未知 backend: $BACKEND（可选 openmm|rosetta|both）" >&2; exit 2 ;;
esac

STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
LOG="${LOGDIR}/13_fullatom_${BACKEND}_${STAGE}_${STAMP}.log"
log() { printf '[%s] %s\n' "$(date -u +%H:%M:%SZ)" "$*" | tee -a "$LOG"; }

# ---- 环境闸门：只检查本次真正会用到的后端 --------------------------------
[ -x "$PY" ] || { echo "FATAL: 找不到 $PY，请先跑 scripts/10_setup_pyrosetta.sh" >&2; exit 1; }

need_rosetta=0
need_openmm=0
for b in "${BACKENDS[@]}"; do
  [ "$b" = rosetta ] && need_rosetta=1
  [ "$b" = openmm ] && need_openmm=1
done

if [ "$need_rosetta" -eq 1 ]; then
  $PY -c 'import pyrosetta' 2>/dev/null || {
    echo "FATAL: $PY 无法 import pyrosetta，请先跑 scripts/10_setup_pyrosetta.sh" >&2; exit 1; }
fi
if [ "$need_openmm" -eq 1 ]; then
  $PY -c 'import openmm, openmm.app, pdbfixer' 2>/dev/null || {
    echo "FATAL: $PY 无法 import openmm/pdbfixer，请先跑 scripts/15_setup_openmm.sh" >&2; exit 1; }
fi

log "== 13 pipeline backend=${BACKEND} stage=${STAGE} relax_rounds=${RELAX_ROUNDS} =="
log "PY=${PY}"

# ---- CSV 统计（按列名而非列位置） ----------------------------------------
# 曾经用 awk -F',' '$5=="error"' 硬编码列位置；两个后端的 FIELDS 顺序不同，
# 一旦位置变了就会静默统计成 0 —— 正是"静默失败"最该被拦住的场景。
# 这里统一用 csv.DictReader 按 status 列名判定，并支持行偏移。
csv_stats() {
  # $1=csv 路径  $2=行偏移 -> 输出 "总行数 新增error数"
  local f="$1" off="${2:-0}"
  if [ ! -f "$f" ]; then echo "0 0"; return; fi
  "$PY" - "$f" "$off" <<'PYEOF'
import csv, sys
path, off = sys.argv[1], int(sys.argv[2])
try:
    rows = list(csv.DictReader(open(path)))
except Exception:
    print("0 0")
    raise SystemExit(0)
new = rows[off:]
err = sum(1 for r in new if (r.get("status") or "").strip() == "error")
print(f"{len(rows)} {err}")
PYEOF
}

log_path() { echo "${ROOT}/outputs/fullatom_$1_$2/reconstruction_log.csv"; }
verify_prefix() { echo "${ROOT}/outputs/verification_fullatom_$1_$2"; }

run_reconstruct() {
  local backend="$1" mode="$2"; shift 2
  local out="${ROOT}/outputs/fullatom_${backend}_${mode}"
  local lcsv="${out}/reconstruction_log.csv"

  # --fresh：物理清空该后端该模式的产物目录。
  # 设两道保险：① 路径必须落在 ${ROOT}/outputs/fullatom_ 之下；
  #            ② 只删目录内部内容，不删目录本身（避免后续 mkdir/写入路径变化）。
  if [ -n "$FRESH" ]; then
    case "$out" in
      "${ROOT}/outputs/fullatom_"*)
        if [ -d "$out" ]; then
          log "   --fresh 清空 ${out}"
          rm -f "${out}/reconstruction_log.csv" "${out}"/*.pdb
        fi
        ;;
      *) echo "拒绝执行 --fresh：路径不在 outputs/fullatom_* 下: $out" >&2; exit 2 ;;
    esac
  fi

  local before
  before=$(csv_stats "$lcsv" 0 | cut -d' ' -f1)

  local script
  if [ "$backend" = rosetta ]; then
    script="${ROOT}/scripts/11_sidechain_reconstruction.py"
  else
    script="${ROOT}/scripts/14_sidechain_reconstruction_openmm.py"
  fi

  # 分片：openmm 后端在单进程内累积 OpenCL 上下文，约 49 个 job 后必炸
  # （clCreateContext(-6)，见 ISSUES §32）。切成 N 个独立短进程串行跑，
  # 每个进程退出即释放驱动侧资源。rosetta 后端无此问题，固定单片。
  local shards="$SHARDS"
  if [ "$backend" = rosetta ]; then shards=1; fi
  if ! printf '%s' "$shards" | grep -Eq '^[1-9][0-9]*$'; then
    echo "FATAL: --shards 必须是正整数，收到: $shards" >&2
    return 1
  fi

  local rc_all=0 i
  for ((i = 0; i < shards; i++)); do
    local label=""
    if [ "$shards" -gt 1 ]; then label=" shard=$i/$shards"; fi
    log "-- 重建 backend=${backend} mode=${mode}${label} 参数: $*"
    if [ "$shards" -gt 1 ]; then
      "$PY" "$script" --mode "$mode" --out-root "$out" \
          --shard-index "$i" --shard-count "$shards" "$@" 2>&1 | tee -a "$LOG"
    else
      "$PY" "$script" --mode "$mode" --out-root "$out" "$@" 2>&1 | tee -a "$LOG"
    fi
    local rc=${PIPESTATUS[0]}
    # 单个分片失败不立刻中断：其余分片仍值得跑完，最后统一判定。
    [ "$rc" -ne 0 ] && rc_all=1
    log "   分片 ${i}/${shards} 结束 rc=${rc}"
  done

  local stats n_new err
  stats=$(csv_stats "$lcsv" "$before")
  n_new=$(echo "$stats" | cut -d' ' -f1)
  err=$(echo "$stats" | cut -d' ' -f2)
  n_new=$((n_new - before))
  log "   重建结束 rc=${rc_all} 新增行=${n_new} error_rows=${err} (shards=${shards})"
  [ "$rc_all" -eq 0 ] && [ "$err" -eq 0 ]
}

run_verify() {
  local backend="$1" mode="$2"
  local out="${ROOT}/outputs/fullatom_${backend}_${mode}"
  local prefix
  prefix=$(verify_prefix "$backend" "$mode")
  log "-- 校验 backend=${backend} mode=${mode}"
  "$PY" "${ROOT}/scripts/12_verify_fullatom_outputs.py" \
      --mode "$mode" \
      --fullatom-root "$out" \
      --log-csv "${out}/reconstruction_log.csv" \
      --out-prefix "$prefix" 2>&1 | tee -a "$LOG"
  local rc=${PIPESTATUS[0]}
  log "   校验结束 rc=${rc} 产物 ${prefix}.csv"
  return "$rc"
}

# 后端专属参数
extra_args() {
  local backend="$1"
  if [ "$backend" = rosetta ]; then
    printf '%s\n' --relax-rounds "$RELAX_ROUNDS"
    [ -n "$PEBB" ] && printf '%s\n' --relax-peptide-bb
  else
    [ -n "$PLATFORM" ] && printf '%s\n' --platform "$PLATFORM"
    [ -n "$NO_ENERGY" ] && printf '%s\n' --no-energy
    local kv
    for kv in ${OPENMM_KV[@]+"${OPENMM_KV[@]}"}; do printf '%s\n' "$kv"; done
  fi
}

common_args() {
  [ -n "$SAMPLES" ] && printf '%s\n' --samples "$SAMPLES"
  [ -n "$SUBSET" ] && printf '%s\n' --subset "$SUBSET"
  [ -n "$LIMIT" ] && printf '%s\n' --limit "$LIMIT"
}

RC=0

do_g3() {
  local b
  for b in "${BACKENDS[@]}"; do
    log "### G3 单条冒烟 backend=${b}"
    # 冒烟固定 --samples 1 --limit 1；不回落到 common_args，避免重复传入 --samples
    mapfile -t e < <(extra_args "$b")
    run_reconstruct "$b" cyclic --samples 1 --limit 1 ${e[@]+"${e[@]}"} || RC=1
    run_verify "$b" cyclic || true
  done
}

do_subset() {
  local b
  for b in "${BACKENDS[@]}"; do
    log "### 子集 8/20（cyclic disulfide_plausible=True）backend=${b}"
    mapfile -t a < <(echo --subset; echo disulfide8; echo --samples; echo all)
    mapfile -t e < <(extra_args "$b")
    run_reconstruct "$b" cyclic "${a[@]}" ${e[@]+"${e[@]}"} || RC=1
    run_verify "$b" cyclic || RC=1
  done
}

do_full() {
  local b
  for b in "${BACKENDS[@]}"; do
    mapfile -t e < <(extra_args "$b")
    log "### cyclic 全量 backend=${b}"
    run_reconstruct "$b" cyclic --samples all ${e[@]+"${e[@]}"} || RC=1
    run_verify "$b" cyclic || RC=1
    log "### linear 对照全量 backend=${b}"
    run_reconstruct "$b" linear --samples all ${e[@]+"${e[@]}"} || RC=1
    run_verify "$b" linear || RC=1
  done
}

do_verify() {
  local b
  for b in "${BACKENDS[@]}"; do
    log "### 仅校验 backend=${b}"
    run_verify "$b" cyclic || RC=1
    run_verify "$b" linear || RC=1
  done
}

case "$STAGE" in
  g3)     do_g3 ;;
  subset) do_subset ;;
  full)   do_full ;;
  verify) do_verify ;;
  all)    do_g3; do_subset; do_full; do_verify ;;
  *) echo "未知 stage: $STAGE（可选 g3|subset|full|verify|all）" >&2; exit 2 ;;
esac

log "== 完成 RC=${RC} 日志: ${LOG} =="
for b in "${BACKENDS[@]}"; do
  for m in cyclic linear; do
    s="$(verify_prefix "$b" "$m").csv"
    [ -f "$s" ] && log "产物: $s ($(($(wc -l < "$s") - 1)) 行)"
  done
done
exit "$RC"
