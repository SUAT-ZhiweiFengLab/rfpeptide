#!/usr/bin/env bash
# =============================================================================
# GGC + 可变长度 + C 模板环肽: 骨架生成阶段 (Stage 1)
#
# 与基线 04_run_baseline.sh 的差异仅两处:
#   1. contigmap.contigs 由 '12-18 A3-117/0' 改为 '16-25 A3-117/0'
#      -> 设计链长 L ∈ [16,25], 因此中间段 N = L-4 ∈ [12,21] 自动满足要求
#   2. 新增 MODE 维度, 同时产出 cyclic(肽键头尾闭合) 与 linear(仅二硫键闭合) 两条产线
#
# 为什么骨架阶段不直接生成 'GGC':
#   run_inference.py 的写出规则是 argmax(seq_init)==21(mask) -> 写成 GLY,
#   因此去 novo 骨架必然是全 GLY。GGC/C 模板只能在 Stage 2 通过改写残基名实现
#   (见 scripts/08_run_proteinmpnn_fixed.sh 顶部的说明)。
#
# 为什么不使用 partial diffusion (方案 A):
#   model_runners.py 在 partial_T 分支硬断言输入 PDB 残基数 == contig 推出的输出总长,
#   而 '16-25' 每次会被随机采样成单一确定长度, 二者不可能同时满足。
#   详见 plans/ggc-template-cyclic-plan.md 第 3 节。
#
# 用法:
#   bash scripts/07_run_template_baseline.sh cyclic smoke   # 1 个 design, 验证链路
#   bash scripts/07_run_template_baseline.sh cyclic full    # 20 个 design, 覆盖 16-25
#   bash scripts/07_run_template_baseline.sh linear full    # 线性骨架对照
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

MODE=${1:-cyclic}
DIAL=${2:-smoke}

case "$MODE" in
  cyclic|linear) ;;
  *) echo "用法: $0 [cyclic|linear] [smoke|full]"; exit 2 ;;
esac

cd "$REPO" || exit 1

# 示例脚本以 './input_pdbs/...' 相对路径引用; 这里从仓库根目录调用, 改用绝对路径
PDB="$REPO/examples/input_pdbs/7zkr_GABARAP.pdb"
[ -f "$PDB" ] || { echo "输入 PDB 不存在: $PDB"; exit 3; }

case "$DIAL" in
  smoke) NUM=1  ;;
  full)  NUM=20 ;;   # 20 条期望在 16-25 的 10 个长度上各覆盖约 2 条
  *) echo "用法: $0 [cyclic|linear] [smoke|full]"; exit 2 ;;
esac

OUT="$ROOT/outputs/templated_$MODE"
PREFIX="$OUT/diffused_ggc_${MODE}"
mkdir -p "$OUT" "$ROOT/logs"

LOG="$ROOT/logs/template_${MODE}_${DIAL}_$(date +%Y%m%d_%H%M%S).log"

# 环化参数按模式组装为数组, 避免拼接字符串时的引号问题
CYCLIC_ARGS=()
if [ "$MODE" = "cyclic" ]; then
  CYCLIC_ARGS+=(inference.cyclic=True inference.cyc_chains='a')
else
  CYCLIC_ARGS+=(inference.cyclic=False)
fi

echo "=============================================================="
echo " Stage 1 骨架生成"
echo "   模式      : $MODE"
echo "   规模      : $DIAL (num_designs=$NUM)"
echo "   contigs   : [16-25 A3-117/0]  -> L in 16..25, N=L-4 in 12..21"
echo "   环化参数  : ${CYCLIC_ARGS[*]}"
echo "   输出前缀  : $PREFIX"
echo "   日志      : $LOG"
echo "=============================================================="

# 关键参数说明:
#   'contigmap.contigs=[16-25 A3-117/0]'
#       -> 16-25 会由 ContigMap.get_sampled_mask 逐 design 随机采样
#          (contigs.py:207-211), 得到 16..25 的整数长度
#   ppi.hotspot_res 保持 6 个热点, 从而继续触发 Complex_base_ckpt.pt
#          (model_runners.py:84-86); 若热点为空且非 scaffoldguided
#          需改用 Base_ckpt.pt, 而该权重当前未完整下载
#   diffuser.T=50 与基线保持一致, 保证可比性
"$PY" ./scripts/run_inference.py \
  --config-name base \
  inference.output_prefix="$PREFIX" \
  inference.num_designs="$NUM" \
  'contigmap.contigs=[16-25 A3-117/0]' \
  inference.input_pdb="$PDB" \
  "${CYCLIC_ARGS[@]}" \
  diffuser.T=50 \
  ppi.hotspot_res="['A51','A52','A50','A48','A62','A65']" \
  2>&1 | tee "$LOG"

rc=${PIPESTATUS[0]}
echo "== 退出码: $rc =="

# ---- 长度分布统计: 直接数链 A 的 Cα 原子数 ----
echo "== 设计链 A 长度分布 =="
"$PY" - "$OUT" <<'PY'
import glob, os, sys
from collections import Counter

out = sys.argv[1]
rows = []
for pdb in sorted(glob.glob(os.path.join(out, "*.pdb"))):
    if "/traj/" in pdb:
        continue
    n = 0
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[21] == "A" and line[12:16].strip() == "CA":
                n += 1
    rows.append((os.path.basename(pdb), n))

if not rows:
    print("  未找到 PDB")
    sys.exit(0)

for name, n in rows:
    n_mid = n - 4
    ok = "OK" if 16 <= n <= 25 else "OUT-OF-RANGE"
    print(f"  {name:<44} L={n:<3} N={n_mid:<3} {ok}")

dist = Counter(n for _, n in rows)
print("  长度直方图:", dict(sorted(dist.items())))
bad = [r for r in rows if not (16 <= r[1] <= 25)]
print(f"  合计 {len(rows)} 条, 超范围 {len(bad)} 条")
PY

echo "== 产物 =="
ls -l "$OUT"/*.pdb 2>/dev/null | head -25
exit $rc
