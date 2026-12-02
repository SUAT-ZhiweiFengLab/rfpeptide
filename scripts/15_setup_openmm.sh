#!/usr/bin/env bash
# =============================================================================
# 15_setup_openmm.sh
#
# Phase 3 的 G1' 环境闸门（OpenMM 回退路线，无需任何许可凭据）。
#
# 设计原则
#   1. 与 scripts/10_setup_pyrosetta.sh 装进**同一个**环境：
#      ENV_NAME=rfpeptides_pyrosetta。OpenMM 与 PyRosetta 无依赖冲突，
#      合并成一个「全原子后端环境」，将来凭据到位可直接接回 Rosetta 分支。
#   2. 绝不污染已验证的 rfpeptides 环境（Python 3.9 + torch 2.3.1 + dgl 2.3.0）。
#   3. 本机全局 PYTHONPATH 指向 /opt/ros/jazzy/lib/python3.12/site-packages，
#      会遮蔽本环境(3.10)并污染 pip 依赖视图 —— 入口即清除。
#
# 安装通道
#   conda（默认）: conda-forge 的 openmm + pdbfixer，含编译好的 CUDA 平台，最省事
#   pip         : openmm + pdbfixer 的 wheel，无 conda solver 依赖，但 CUDA 平台需自备驱动
#   两者都无需账号。
#
# 四项自检（任一失败即 die，不进入下一步）
#   1. import openmm + pdbfixer，打印版本
#   2. ForceField('amber14-all.xml','implicit/gbn2.xml') 可加载
#   3. 对 7zkr_GABARAP.pdb 建 Topology 并 createSystem 成功
#   4. 报告可用平台（CUDA / OpenCL / CPU），CUDA 不可用只告警不中止
#
# 用法
#   bash scripts/15_setup_openmm.sh
#   bash scripts/15_setup_openmm.sh --channel pip
#   bash scripts/15_setup_openmm.sh --check-only
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

# 环境隔离：清除外部 PYTHONPATH（见头部说明第 3 条）
if [ -n "${PYTHONPATH:-}" ]; then
  echo "[warn] 检测到外部 PYTHONPATH，已屏蔽: ${PYTHONPATH}" >&2
  export PYTHONPATH_SAVED_BY_15="${PYTHONPATH}"
  unset PYTHONPATH
fi
export PYTHONNOUSERSITE=1

ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ROOT="${CONDA_ROOT:-${CONDA_BASE}}"
CONDA="${CONDA_ROOT}/bin/conda"
ENV_NAME="${ENV_NAME:-${CONDA_ENV_FA}}"
PY_VER="${PY_VER:-3.10}"
CRYSTAL="${CRYSTAL:-${ROOT}/repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb}"
INFO_OUT="${ROOT}/env/openmm-info.txt"
LOGDIR="${ROOT}/logs"
mkdir -p "$LOGDIR" "${ROOT}/env"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
LOG="${LOGDIR}/15_setup_openmm_${STAMP}.log"

CHANNEL="conda"
CHECK_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --channel=*) CHANNEL="${arg#*=}" ;;
    --channel)   CHANNEL="__next__" ;;
    --check-only) CHECK_ONLY=1 ;;
    -h|--help) sed -n '2,45p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) if [ "$CHANNEL" = "__next__" ]; then CHANNEL="$arg"; else echo "未知参数: $arg" >&2; exit 2; fi ;;
  esac
done
[ "$CHANNEL" = "__next__" ] && CHANNEL="conda"

log() { printf '[%s] %s\n' "$(date -u +%H:%M:%SZ)" "$*" | tee -a "$LOG"; }
die() { log "FATAL: $*"; exit 1; }

log "== 15_setup_openmm.sh 通道=${CHANNEL} env=${ENV_NAME} py=${PY_VER} =="
log "ROOT=${ROOT}"
log "日志: ${LOG}"

# ---------------------------------------------------------------- 0. 前置检查
[ -x "$CONDA" ] || die "找不到 conda: $CONDA（可用 CONDA_ROOT 覆盖）"

AVAIL_KB=$(df -Pk "$ROOT" | awk 'NR==2{print $4}')
AVAIL_GB=$(( AVAIL_KB / 1024 / 1024 ))
log "可用磁盘: ${AVAIL_GB} GB"
if [ "$AVAIL_GB" -lt 5 ]; then
  log "WARN: 可用空间 < 5 GB，openmm + pdbfixer 可能装不下"
  [ "$CHECK_ONLY" -eq 1 ] || die "磁盘不足，已中止"
fi

[ -f "$CRYSTAL" ] || log "WARN: 自检用晶体文件不存在: $CRYSTAL（第 3 项自检会跳过）"

# ---------------------------------------------------------------- 1. 环境
env_exists() { [ -x "${CONDA_ROOT}/envs/${ENV_NAME}/bin/python" ]; }
env_py()     { "${CONDA_ROOT}/envs/${ENV_NAME}/bin/python" "$@"; }
has_openmm() { env_py -c 'import openmm, pdbfixer' >/dev/null 2>&1; }

if [ "$CHECK_ONLY" -eq 0 ] && ! env_exists; then
  log "环境不存在，先创建 ${ENV_NAME} (python=${PY_VER}) ..."
  "$CONDA" create -y -n "$ENV_NAME" "python=${PY_VER}" pip 2>&1 | tail -5 | tee -a "$LOG"
fi
env_exists || die "环境不存在: ${CONDA_ROOT}/envs/${ENV_NAME}（先跑 scripts/10_setup_pyrosetta.sh 或去掉 --check-only）"

# ---------------------------------------------------------------- 2. 安装
if [ "$CHECK_ONLY" -eq 0 ]; then
  if has_openmm; then
    log "openmm + pdbfixer 已可导入，跳过安装"
  else
    if [ "$CHANNEL" = "conda" ]; then
      log "安装通道 conda: conda-forge openmm + pdbfixer"
      "$CONDA" install -y -n "$ENV_NAME" \
        -c https://mirrors.nju.edu.cn/anaconda/cloud/conda-forge \
        -c conda-forge \
        openmm pdbfixer 2>&1 | tail -40 | tee -a "$LOG"
      has_openmm || {
        log "conda 通道失败，自动回退 pip 通道"
        CHANNEL="pip"
      }
    fi
    if [ "$CHANNEL" = "pip" ] || ! has_openmm; then
      log "安装通道 pip: openmm + pdbfixer"
      env_py -m pip install --upgrade pip setuptools wheel 2>&1 | tail -4 | tee -a "$LOG"
      env_py -m pip install openmm pdbfixer 2>&1 | tail -25 | tee -a "$LOG"
      has_openmm || die "openmm/pdbfixer 安装失败，见日志 $LOG"
    fi
  fi
fi

# ---------------------------------------------------------------- 3. 四项自检
log "自检 1/4: import openmm + pdbfixer"
env_py - <<'PY' 2>&1 | tee -a "$LOG"
import openmm, pdbfixer
print(f"  openmm={openmm.version.version}  pdbfixer={getattr(pdbfixer,'__version__','?')}")
PY
[ "${PIPESTATUS[0]}" -eq 0 ] || die "导入 openmm/pdbfixer 失败"

log "自检 2/4: 加载 amber14-all.xml + implicit/gbn2.xml"
env_py - <<'PY' 2>&1 | tee -a "$LOG"
from openmm.app import ForceField
ff = ForceField('amber14-all.xml', 'implicit/gbn2.xml')
print(f"  ForceField OK, 谐振子参数条数={len(list(ff.getGenerators()))}")
PY
[ "${PIPESTATUS[0]}" -eq 0 ] || die "力场文件加载失败（openmm-forcefields 或数据目录不完整）"

log "自检 3/4: 晶体 -> PDBFixer 补全 -> createSystem（与脚本 14 真实路径一致）"
# 说明：7zkr 晶体是 X-ray 结构，无氢且部分侧链/末端有缺失，
# 直接 createSystem 必然报 "No template found ... missing N H atoms"。
# 因此自检必须走 PDBFixer 补全路径 —— 这正是脚本 14 要用的那条路，
# 用真实路径做自检，G1' 才具备预测力。
if [ -f "$CRYSTAL" ]; then
  CRYSTAL="$CRYSTAL" env_py - <<'PY' 2>&1 | tee -a "$LOG"
import os
import openmm
from openmm.app import PDBFile, ForceField
from pdbfixer import PDBFixer
p = os.environ["CRYSTAL"]
fx = PDBFixer(filename=p)
n_atom0 = fx.topology.getNumAtoms()
print(f"  载入晶体: 原子={n_atom0} 残基={fx.topology.getNumResidues()} 链={sum(1 for _ in fx.topology.chains())}")
# 关键：晶体含 HETATM 配体（7zkr 里叫 LE1，实为甲硫氨酸类似物），
# 力场没有它的模板。真实管线中 parse_pdb_chains() 只读 ATOM 行，
# 本就不会带入配体；此处必须用同一语义把它剔除，否则自检失败纯属假阳性。
fx.removeHeterogens(keepWater=False)
fx.findMissingResidues()
fx.missingResidues = {}          # 自检不补整段缺失残基（真实运行时也需谨慎）
fx.findNonstandardResidues()
fx.replaceNonstandardResidues()
fx.findMissingAtoms()
n_missing_atoms = sum(len(v) for v in fx.missingAtoms.values())
print(f"  剔除配体后: 原子={fx.topology.getNumAtoms()} 缺失重原子={n_missing_atoms} 缺失残基段={len(fx.missingResidues)}")
fx.addMissingAtoms()
fx.addMissingHydrogens(7.0)
print(f"  补全后原子={fx.topology.getNumAtoms()}")
ff = ForceField('amber14-all.xml', 'implicit/gbn2.xml')
sysm = ff.createSystem(fx.topology, nonbondedMethod=openmm.app.NoCutoff,
                       constraints=None, rigidWater=False)
print(f"  createSystem OK: 力数={sysm.getNumForces()} 系统粒子={sysm.getNumParticles()}")
PY
  [ "${PIPESTATUS[0]}" -eq 0 ] || die "PDBFixer 补全 + createSystem 失败（力场模板缺失或结构异常）"
else
  log "  SKIP: 晶体文件不存在"
fi

log "自检 4/4: 探测平台（区分「已注册」与「能真正加载」）"
env_py - <<'PY' 2>&1 | tee -a "$LOG"
import openmm

# 不能拿 Platform.getPropertyValue() 当加载检验：在 Python 绑定里它是
# 静态函数签名 getPropertyValue(platform, property)，用实例调用会漏掉 platform
# 参数并抛 TypeError，极易被误读成"该平台不可用"。
# 唯一可靠的检验是真实建一个极小 Context —— 它会 dlopen 平台插件、
# 初始化驱动/PTX，失败原因（如 PTX 版本不兼容）也在这里才暴露出来。
def _probe_system():
    s = openmm.System()
    s.setDefaultPeriodicBoxVectors(openmm.Vec3(1, 0, 0),
                                   openmm.Vec3(0, 1, 0),
                                   openmm.Vec3(0, 0, 1))
    s.addParticle(1.0)
    return s

registered, loadable = [], []
for name in ("CUDA", "OpenCL", "CPU", "Reference"):
    try:
        pl = openmm.Platform.getPlatformByName(name)
    except Exception:
        continue                      # 未注册，直接跳过
    registered.append(name)
    try:
        ctx = openmm.Context(_probe_system(), openmm.VerletIntegrator(0.001), pl)
        del ctx                       # 立刻释放，避免占住显存
        loadable.append(name)
    except Exception as e:
        print(f"  {name} 已注册但加载失败: {type(e).__name__}: {str(e).splitlines()[0][:130]}")
print("  已注册平台:", ", ".join(registered) if registered else "无")
print("  可加载平台:", ", ".join(loadable) if loadable else "无（将退回 Reference，速度很慢）")
try:
    print(f"  默认平台: {openmm.Platform.getPlatform(0).getName()}")
except Exception as e:
    print(f"  默认平台: 探测失败 {type(e).__name__}")
import openmm.version as V
print(f"  CUDA 编译版本={getattr(V,'cuda_compiled_version',None)}  OpenCL={getattr(V,'opencl_compiled_version',None)}")
PY

# ---------------------------------------------------------------- 4. 写信息文件
log "写 ${INFO_OUT}"
env_py - "$INFO_OUT" "$ENV_NAME" "$CONDA_ROOT" "$LOG" <<'PY' 2>&1 | tail -20 | tee -a "$LOG"
import json, os, platform, subprocess, sys, datetime
out, env_name, conda_root, log = sys.argv[1:5]
import openmm, pdbfixer
try:
    import numpy as np
    npv = np.__version__
except Exception:
    npv = "NA"
prefix = os.path.dirname(os.path.dirname(openmm.__file__))
def du(path):
    try:
        return int(subprocess.check_output(["du", "-sb", path]).split()[0])
    except Exception:
        return -1
# 与自检 4 同一套判据：真实创建极小 Context 才算"能加载"。
# （Platform.getPropertyValue 在 Python 绑定里是静态签名，不可用实例调用）
def _probe_system():
    s = openmm.System()
    s.setDefaultPeriodicBoxVectors(openmm.Vec3(1, 0, 0),
                                   openmm.Vec3(0, 1, 0),
                                   openmm.Vec3(0, 0, 1))
    s.addParticle(1.0)
    return s

registered, loadable, load_errors = [], [], {}
for name in ("CUDA", "OpenCL", "CPU", "Reference"):
    try:
        pl = openmm.Platform.getPlatformByName(name)
    except Exception:
        continue
    registered.append(name)
    try:
        ctx = openmm.Context(_probe_system(), openmm.VerletIntegrator(0.001), pl)
        del ctx
        loadable.append(name)
    except Exception as e:
        load_errors[name] = f"{type(e).__name__}: {str(e).splitlines()[0][:130]}"

def _default_platform_name():
    """OpenMM 实际会优先选用的平台名（脚本 14 需把它写进每行产物的 openmm_platform 列）。"""
    try:
        return openmm.Platform.getPlatform(0).getName()
    except Exception:
        return None

info = {
    "generated_at_utc": datetime.datetime.utcnow().isoformat(timespec="seconds") + "Z",
    "host": platform.node(),
    "backend": "openmm",
    "env_name": env_name,
    "env_path": os.path.join(conda_root, "envs", env_name),
    "python_version": platform.python_version(),
    "openmm_version": openmm.version.version,
    "openmm_full_version": openmm.version.full_version,
    "pdbfixer_version": getattr(pdbfixer, "__version__", "unknown"),
    "numpy_version": npv,
    "openmm_prefix": prefix,
    "platforms_registered": registered,
    "platforms_loadable": loadable,
    "platforms_available": loadable,
    "platform_load_errors": load_errors,
    "platform_default": _default_platform_name(),
    "cuda_compiled_version": str(getattr(openmm.version, "cuda_compiled_version", None)),
    "opencl_compiled_version": str(getattr(openmm.version, "opencl_compiled_version", None)),
    "cuda_compiled": bool(getattr(openmm.version, "cuda_compiled_version", None)),
    "cca": platform.machine(),
    "du_bytes": du(prefix),
    "install_log": log,
    "crystal_source": "repos/RFdiffusion/examples/input_pdbs/7zkr_GABARAP.pdb",
    "forcefield": ["amber14-all.xml", "implicit/gbn2.xml"],
    "note": "无需许可；dE_interaction 为固定构象相互作用能，非结合自由能，不可与 Rosetta dG_separated 比较",
}
with open(out, "w") as fh:
    json.dump(info, fh, indent=2, ensure_ascii=False)
    fh.write("\n")
print(json.dumps(info, indent=2, ensure_ascii=False))
PY

log "== G1' 完成 =="
log "环境: ${CONDA_ROOT}/envs/${ENV_NAME}"
log "信息: ${INFO_OUT}"
log "下一步: python scripts/11_sidechain_reconstruction.py --mode cyclic --dry-run --samples 1"
