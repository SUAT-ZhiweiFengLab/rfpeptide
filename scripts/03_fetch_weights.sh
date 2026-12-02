#!/usr/bin/env bash
# =============================================================================
# RFdiffusion / RFpeptides 预训练权重下载
#
# 权重托管在 files.ipd.uw.edu (IPD/UW)，国内单连接实测仅 ~8 KB/s。
# 因此优先使用 aria2c 多连接分片下载 (-x16 -s16)，否则回退到 wget -c。
#
# 关键: 本例 (design_macrocyclic_binder.sh) 设置了 ppi.hotspot_res，
#       依据 rfdiffusion/inference/model_runners.py:84-86，
#       run_inference.py 会自动选择 **Complex_base_ckpt.pt**。
#       Base_ckpt.pt 仅为其它非 hotspot 场景所需，本脚本默认只下 Complex，
#       可用 --all 一并下载 Base。
#
# 用法:
#   bash scripts/03_fetch_weights.sh            # 前台下载 Complex（默认）
#   bash scripts/03_fetch_weights.sh --all      # Complex + Base
#   bash scripts/03_fetch_weights.sh --background [--all]
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

ROOT="${ROOT}"
DEST=$ROOT/weights/rfdiffusion
LOG=$ROOT/weights/download.log
mkdir -p "$DEST"

BASE_URL=http://files.ipd.uw.edu/pub/RFdiffusion

# name|sha1-dir|expected_size_bytes
MANIFEST=(
  "Complex_base_ckpt.pt|e29311f6f1bf1af907f9ef9f44b8328b|483619179"
  "Base_ckpt.pt|6f5902ac237024bdd0c176cb93063dc4|483616107"
)

resolve() {
    case "$1" in
        Complex*) echo "Complex_base_ckpt.pt|e29311f6f1bf1af907f9ef9f44b8328b|483619179" ;;
        Base*)    echo "Base_ckpt.pt|6f5902ac237024bdd0c176cb93063dc4|483616107" ;;
    esac
}

fetch_aria2() {
    local name=$1 hash=$2 expect=$3
    local url="$BASE_URL/$hash/$name"
    local out="$DEST/$name"
    echo "[$(date -Iseconds)] START(aria2c) $name expect=$expect" >> "$LOG"
    # -x16 -s16: 16 连接分片; -k1M: 1MB 分片; -c: 续传已有分片;
    # --max-tries=0: 无限重试; --file-allocation=none: 预分配会拖慢
    aria2c -x16 -s16 -k1M -c \
           --max-tries=0 --retry-wait=10 --timeout=60 --connect-timeout=30 \
           --file-allocation=none --allow-overwrite=true --auto-file-renaming=false \
           --summary-interval=60 --console-log-level=warn \
           -d "$DEST" -o "$name" "$url" >> "$LOG" 2>&1 &
    local pid=$!
    echo "  aria2c pid=$pid  -> $out"
    wait $pid
    local rc=$?
    local got=0; [ -e "$out" ] && got=$(stat -c%s "$out")
    if [ $rc -eq 0 ] && [ "$got" = "$expect" ]; then
        echo "[$(date -Iseconds)] DONE  $name $got bytes" >> "$LOG"
        return 0
    fi
    echo "[$(date -Iseconds)] FAIL  $name rc=$rc got=$got expect=$expect" >> "$LOG"
    return 1
}

fetch_wget() {
    local name=$1 hash=$2 expect=$3
    local url="$BASE_URL/$hash/$name"
    local out="$DEST/$name"
    echo "[$(date -Iseconds)] START(wget) $name" >> "$LOG"
    wget -c --tries=0 --timeout=60 --waitretry=10 --retry-connrefused \
         --progress=dot:giga -O "$out" "$url" >> "$LOG" 2>&1
    local rc=$?
    local got=0; [ -e "$out" ] && got=$(stat -c%s "$out")
    if [ $rc -eq 0 ] && [ "$got" = "$expect" ]; then
        echo "[$(date -Iseconds)] DONE  $name $got bytes" >> "$LOG"
        return 0
    fi
    echo "[$(date -Iseconds)] FAIL  $name rc=$rc got=$got expect=$expect" >> "$LOG"
    return 1
}

fetch_one() {
    local name=$1 hash=$2 expect=$3
    if command -v aria2c >/dev/null 2>&1; then
        fetch_aria2 "$name" "$hash" "$expect" && return 0
        echo "[$(date -Iseconds)] aria2c 失败，回退 wget" >> "$LOG"
    fi
    fetch_wget "$name" "$hash" "$expect"
}

WANT_ALL=0
BACKGROUND=0
for a in "$@"; do
    [ "$a" = "--all" ] && WANT_ALL=1
    [ "$a" = "--background" ] && BACKGROUND=1
done

TARGETS=("Complex_base_ckpt.pt|e29311f6f1bf1af907f9ef9f44b8328b|483619179")
if [ $WANT_ALL -eq 1 ]; then TARGETS+=("Base_ckpt.pt|6f5902ac237024bdd0c176cb93063dc4|483616107"); fi

echo "== 待下载 =="
for spec in "${TARGETS[@]}"; do
    IFS='|' read -r n h e <<< "$spec"
    cmd=$(command -v aria2c >/dev/null 2>&1 && echo aria2c || echo wget)
    cur=0; [ -e "$DEST/$n" ] && cur=$(stat -c%s "$DEST/$n")
    printf "  %-24s already=%s / expect=%s  via=%s\n" "$n" "$cur" "$e" "$cmd"
    printf "    %s/%s/%s\n" "$BASE_URL" "$h" "$n"
done

if [ $BACKGROUND -eq 1 ]; then
    echo "== 后台下载，日志: $LOG =="
    for spec in "${TARGETS[@]}"; do
        IFS='|' read -r n h e <<< "$spec"
        nohup bash -c "
            $(declare -f fetch_aria2 fetch_wget fetch_one)
            DEST='$DEST'; LOG='$LOG'; BASE_URL='$BASE_URL'
            fetch_one '$n' '$h' '$e'
        " >/dev/null 2>&1 &
        echo "  launched pid=$! for $n"
    done
    echo "== 进度: tail -f $LOG ; ls -l $DEST =="
else
    echo "== 前台下载 =="
    for spec in "${TARGETS[@]}"; do
        IFS='|' read -r n h e <<< "$spec"
        fetch_one "$n" "$h" "$e" || true
    done
fi
