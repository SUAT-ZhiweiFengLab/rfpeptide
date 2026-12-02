#!/usr/bin/env bash
# =============================================================================
# 10_setup_pyrosetta.sh
#
# Phase 3 的 G1 环境闸门：为侧链重建建立**独立**的 PyRosetta 环境。
#
# 设计原则
#   1. 绝对不污染已验证通过的 rfpeptides 环境（Python 3.9 + torch 2.3.1 + dgl）。
#      PyRosetta 与 dgl/torch 无依赖交集，隔离后 Phase 1/2 的 320 条序列成果零风险。
#   2. 两个环境只通过 PDB 文件通信，不做 python 级耦合。
#   3. 凭据只从环境变量 / 凭据文件读取，绝不写进脚本或 shell history。
#
# 许可说明
#   PyRosetta 需要学术许可。两种安装通道：
#     A) pip  pyrosetta-installer（推荐，wheel 干净，不需 conda solver）
#     B) conda  从 https://conda.graylab.jhu.edu 安装（solver 慢，易与本地频道冲突）
#   两条通道都需要 rosettacommons.org 账号，否则下载会 401。
#
# 用法
#   export ROSETTACOMMONS_USERNAME='you@inst.edu'
#   export ROSETTACOMMONS_PASSWORD='***'
#   bash scripts/10_setup_pyrosetta.sh                # 默认 pip 通道，py3.10
#   bash scripts/10_setup_pyrosetta.sh --channel conda
#   bash scripts/10_setup_pyrosetta.sh --check-only    # 只做自检，不安装
#
# 凭据也可以放在 ~/.pyrosetta_credentials （chmod 600），文件内容两行：
#   username=you@inst.edu
#   password=***
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

# 环境隔离关键项：本机 PYTHONPATH 全局含 /opt/ros/jazzy/lib/python3.12/site-packages，
# 排在 sys.path 前端。它会遮蔽本环境(3.10)的包、污染 pip 依赖视图，
# 并可能让 pyrosetta_installer / import pyrosetta 以极隐蔽的方式失败。
if [ -n "${PYTHONPATH:-}" ]; then
  echo "[warn] 检测到外部 PYTHONPATH，已屏蔽: ${PYTHONPATH}" >&2
  export PYTHONPATH_SAVED_BY_10="${PYTHONPATH}"
  unset PYTHONPATH
fi
export PYTHONNOUSERSITE=1

ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ROOT="${CONDA_ROOT:-${CONDA_BASE}}"
CONDA="${CONDA_ROOT}/bin/conda"
ENV_NAME="${ENV_NAME:-${CONDA_ENV_FA}}"
PY_VER="${PY_VER:-3.10}"
CRYSTAL="${CRYSTAL:-${ROOT}/repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb}"
INFO_OUT="${ROOT}/env/pyrosetta-info.txt"
LOGDIR="${ROOT}/logs"
mkdir -p "$LOGDIR" "${ROOT}/env"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
LOG="${LOGDIR}/10_setup_pyrosetta_${STAMP}.log"

CHANNEL="pip"
CHECK_ONLY=0
SKIP_SMOKE=0
for arg in "$@"; do
  case "$arg" in
    --channel=*) CHANNEL="${arg#*=}" ;;
    --channel)   CHANNEL="__next__" ;;
    --check-only) CHECK_ONLY=1 ;;
    --skip-smoke) SKIP_SMOKE=1 ;;
    -h|--help) sed -n '2,40p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) if [ "$CHANNEL" = "__next__" ]; then CHANNEL="$arg"; else echo "未知参数: $arg" >&2; exit 2; fi ;;
  esac
done
[ "$CHANNEL" = "__next__" ] && CHANNEL="pip"

log() { printf '[%s] %s\n' "$(date -u +%H:%M:%SZ)" "$*" | tee -a "$LOG"; }
die() { log "FATAL: $*"; exit 1; }

log "== 10_setup_pyrosetta.sh 通道=${CHANNEL} env=${ENV_NAME} py=${PY_VER} =="
log "ROOT=${ROOT}"
log "日志: ${LOG}"

# ---------------------------------------------------------------- 0. 前置检查
[ -x "$CONDA" ] || die "找不到 conda: $CONDA（可用 CONDA_ROOT 覆盖）"

# 磁盘预检：PyRosetta 解压后约 5~8 GB，环境本体约 1.5 GB
AVAIL_KB=$(df -Pk "$ROOT" | awk 'NR==2{print $4}')
AVAIL_GB=$(( AVAIL_KB / 1024 / 1024 ))
log "可用磁盘: ${AVAIL_GB} GB"
if [ "$AVAIL_GB" -lt 12 ]; then
  log "WARN: 可用空间 < 12 GB，PyRosetta 解压可能失败。建议先清理再继续。"
  [ "$CHECK_ONLY" -eq 1 ] || die "磁盘不足，已中止（确认可继续请手动执行或释放空间）"
fi

# ---------------------------------------------------------------- 1. 凭据解析
resolve_creds() {
  if [ -n "${ROSETTACOMMONS_USERNAME:-}" ] && [ -n "${ROSETTACOMMONS_PASSWORD:-}" ]; then
    log "凭据来源: 环境变量"
    return 0
  fi
  local f="${HOME}/.pyrosetta_credentials"
  if [ -f "$f" ]; then
    # shellcheck disable=SC1090
    set -a; . "$f"; set +a
    # 兼容 username= / password= 命名
    [ -z "${ROSETTACOMMONS_USERNAME:-}" ] && [ -n "${username:-}" ] && ROSETTACOMMONS_USERNAME="$username"
    [ -z "${ROSETTACOMMONS_PASSWORD:-}" ] && [ -n "${password:-}" ] && ROSETTACOMMONS_PASSWORD="$password"
    if [ -n "${ROSETTACOMMONS_USERNAME:-}" ] && [ -n "${ROSETTACOMMONS_PASSWORD:-}" ]; then
      log "凭据来源: $f"
      return 0
    fi
  fi
  return 1
}

# ---------------------------------------------------------------- 2. 环境存在性
env_exists() { [ -x "${CONDA_ROOT}/envs/${ENV_NAME}/bin/python" ]; }
env_py()     { "${CONDA_ROOT}/envs/${ENV_NAME}/bin/python" "$@"; }
has_pyrosetta() { env_py -c 'import pyrosetta' >/dev/null 2>&1; }

# ---------------------------------------------------------------- 3. 安装：环境创建
if [ "$CHECK_ONLY" -eq 0 ]; then
  if env_exists; then
    log "环境已存在: ${CONDA_ROOT}/envs/${ENV_NAME}"
  else
    log "创建环境 ${ENV_NAME} (python=${PY_VER}) ..."
    "$CONDA" create -y -n "$ENV_NAME" "python=${PY_VER}" pip 2>&1 | tee -a "$LOG"
    env_exists || die "环境创建失败"
  fi

  if has_pyrosetta; then
    log "pyrosetta 已可导入，跳过安装"
  else
    resolve_creds || die "缺少 PyRosetta 凭据。请设置 ROSETTACOMMONS_USERNAME / ROSETTACOMMONS_PASSWORD（或写 ~/.pyrosetta_credentials）"

    if [ "$CHANNEL" = "pip" ]; then
      log "安装通道 pip: pyrosetta-installer"
      env_py -m pip install --upgrade pip setuptools wheel 2>&1 | tail -5 | tee -a "$LOG"
      env_py -m pip install pyrosetta-installer 2>&1 | tail -20 | tee -a "$LOG"
      log "运行 pyrosetta_installer（需要联网下载 ~5 GB，耗时较长，请耐心）..."
      env_py - <<'PY' 2>&1 | tee -a "$LOG"
import os, sys
from pyrosetta_installer import install_pyrosetta
user = os.environ["ROSETTACOMMONS_USERNAME"]
pw   = os.environ["ROSETTACOMMONS_PASSWORD"]
kw = {}
if os.environ.get("PYROSETTA_VERSION"):
    kw["version"] = os.environ["PYROSETTA_VERSION"]
print(f"[installer] user={user} kwargs={kw}", flush=True)
install_pyrosetta(**kw)
print("[installer] done", flush=True)
PY
      [ "${PIPESTATUS[0]}" -eq 0 ] || die "pyrosetta_installer 失败，见日志 $LOG"

    elif [ "$CHANNEL" = "conda" ]; then
      log "安装通道 conda: https://conda.graylab.jhu.edu"
      log "注意：graylab solver 很慢，单次可能需要 10~30 分钟"
      # 凭据通过 conda 的 token 机制较少用，主流做法仍是先 pip installer。
      "$CONDA" install -y -n "$ENV_NAME" -c https://conda.graylab.jhu.edu pyrosetta 2>&1 | tail -60 | tee -a "$LOG"
      [ "${PIPESTATUS[0]}" -eq 0 ] || die "conda 通道安装失败，见日志 $LOG"
    else
      die "未知通道: $CHANNEL（可选 pip | conda）"
    fi

    has_pyrosetta || die "安装后仍无法 import pyrosetta，见日志 $LOG"
  fi
fi

# ---------------------------------------------------------------- 4. 自检 G1
if [ "$SKIP_SMOKE" -eq 0 ]; then
  env_exists || die "环境不存在，无法自检"
  has_pyrosetta || die "pyrosetta 不可导入，无法自检"
  [ -f "$CRYSTAL" ] || die "晶体文件不存在: $CRYSTAL"

  log "自检 1/4: import + init(silent) + 版本"
  env_py -c '
import pyrosetta
pyrosetta.init(extra_options="-mute all")
import pyrosetta.rosetta as R
print("VERSION", getattr(pyrosetta, "__version__", "n/a"))
print("ROSETTA_RELEASE", R.utility.release_version())
' 2>&1 | tee -a "$LOG" || die "自检 1 失败"

  log "自检 2/4: pose_from_pdb 读晶体链"
  env_py - "$CRYSTAL" <<'PY' 2>&1 | tee -a "$LOG"
import sys, pyrosetta
pyrosetta.init(extra_options="-mute all")
p = pyrosetta.pose_from_pdb(sys.argv[1])
print("N_RESIDUE", p.total_residue())
print("CHAINS", [p.pdb_info().chain(i) for i in range(1, p.total_residue()+1)][:3], "...")
PY
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "自检 2 失败"

  log "自检 3/4: ref2015 + 二硫键项可加载"
  env_py - <<'PY' 2>&1 | tee -a "$LOG"
import pyrosetta
pyrosetta.init(extra_options="-mute all")
sf = pyrosetta.create_score_function("ref2015")
for t in ("dslf_fa13", "fa_rep", "fa_atr", "hbond_sr_bb"):
    print("TERM", t, "OK" if sf.get_weight(t) is not None else "MISSING")
print("SCORE_TYPE", sf.get_name())
PY
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "自检 3 失败"

  log "自检 4/4: numpy / 执行位"
  env_py -c 'import numpy; print("NUMPY", numpy.__version__)' 2>&1 | tee -a "$LOG"
  chmod +x "${BASH_SOURCE[0]}" 2>/dev/null || true
fi

# ---------------------------------------------------------------- 5. 写 env/pyrosetta-info.txt
{
  echo "# PyRosetta 环境信息（由 scripts/10_setup_pyrosetta.sh 生成）"
  echo "generated_at_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "host=$(hostname)"
  echo "channel=${CHANNEL}"
  echo "env_name=${ENV_NAME}"
  echo "env_path=${CONDA_ROOT}/envs/${ENV_NAME}"
  echo "conda_version=$("$CONDA" --version 2>/dev/null | awk '{print $2}')"
  if env_exists; then
    echo "python_version=$(env_py -c 'import sys;print(".".join(map(str,sys.version_info[:3])))' 2>/dev/null)"
    echo "pyrosetta_version=$(env_py -c 'import pyrosetta;print(getattr(pyrosetta,"__version__","n/a"))' 2>/dev/null || echo MISSING)"
    echo "rosetta_release=$(env_py -c 'import pyrosetta.rosetta as R;print(R.utility.release_version())' 2>/dev/null || echo MISSING)"
    echo "numpy_version=$(env_py -c 'import numpy;print(numpy.__version__)' 2>/dev/null || echo MISSING)"
    echo "pyrosetta_prefix=$(env_py -c 'import pyrosetta,os;print(os.path.dirname(pyrosetta.__file__))' 2>/dev/null || echo MISSING)"
    echo "du_bytes=$(du -sb "${CONDA_ROOT}/envs/${ENV_NAME}" 2>/dev/null | awk '{print $1}')"
  else
    echo "status=ENV_MISSING"
  fi
  echo "install_log=${LOG}"
  echo "crystal_source=${CRYSTAL}"
} > "$INFO_OUT"
log "已写: $INFO_OUT"
log "== G1 完成。下一步: 用该 env 跑 scripts/11_sidechain_reconstruction.py =="
