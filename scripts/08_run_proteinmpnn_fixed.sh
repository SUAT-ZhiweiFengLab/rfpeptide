#!/usr/bin/env bash
# =============================================================================
# GGC + 可变长度 + C 模板环肽: 序列设计阶段 (Stage 2)
#
# 目标: 每条骨架产出的序列严格满足
#         G  G  C  [ N 个真实氨基酸 ]  C
#         1  2  3   4 .......... L-1   L
#       L ∈ [16,25], N = L-4 ∈ [12,21]
#
# ---------------------------------------------------------------------------
# 为什么必须"先改残基名, 再 fixed_positions"
# ---------------------------------------------------------------------------
# ProteinMPNN 的 --fixed_positions_jsonl 语义是 (protein_mpnn_utils.py:306-311):
#     fixed_position_mask[np.array(fixed_pos_list)-1] = 0.0
# 它只表示"该位点不重新采样", 位点的**残基身份来自输入 PDB 已写的内容**。
# 也就是说, 拿全 GLY 的骨架加 fixed_positions, 只会把 GLY 固定住, 永远得不到 GGC/C。
# 因此本脚本先做残基名模板化:
#     位置 1, 2      -> GLY
#     位置 3, L      -> CYS    (Cys3 与 CysL 形成二硫键完成环化)
# 然后再用 fixed_positions 冻结这 4 个位点, 只让 MPNN 采样中间 N 位。
#
# ---------------------------------------------------------------------------
# 为什么改名为 CYS 却不需要补 CB/SG 原子
# ---------------------------------------------------------------------------
# ProteinMPNN 只解析主链四个原子 (protein_mpnn_utils.py:165):
#     sidechain_atoms = ['N', 'CA', 'C', 'O']
# Cβ 是由 N/CA/C 通过几何公式推导的 (protein_mpnn_utils.py:970), 不读侧链。
# 所以 GLY->CYS 改名不补侧链原子不会破坏 MPNN 的输入表示。
# 但骨架里确实没有 SG 原子, 因此二硫键无法用 Sγ-Sγ(~2.05 Å) 直接判定,
# 只能用 Cα3-CαL 作代理指标 (见 scripts/09_verify_template_outputs.py)。
# 若要真正建立二硫键, 需下游侧链重建 (Rosetta/FoldX/PyRosetta), 属已知限制。
#
# ---------------------------------------------------------------------------
# 关于 --omit_AAs C
# ---------------------------------------------------------------------------
# 中间段禁止出现游离 Cys, 避免与模板 Cys 竞争形成错误的二硫键。
# 固定位点不受影响: sample() 中 S = where(chain_M_pos>0, S, S_true),
# 固定位点回填输入序列 (即我们改写的 GLY/CYS), omit 只作用于被采样位点。
#
# ---------------------------------------------------------------------------
# 与基线 06 的差异
# ---------------------------------------------------------------------------
#   1. 去掉 --tied_positions_jsonl (环化改由 Cys3-CysL 二硫键承担,
#      不再需要把第 1 位与第 L 位绑成同一位点)
#   2. 新增 --fixed_positions_jsonl 冻结 4 个模板位点
#   3. 新增 --omit_AAs C
#   4. 输入改为主体化后的 outputs/templated_stage2/*.pdb
#
# 用法:
#   bash scripts/08_run_proteinmpnn_fixed.sh              # 处理 cyclic 与 linear 两条产线
#   bash scripts/08_run_proteinmpnn_fixed.sh cyclic        # 只处理 cyclic
# =============================================================================
set -uo pipefail

# --- release 版路径参数化（同事换机只改这两行，或用环境变量覆盖）---
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
CONDA_ENV="${CONDA_ENV:-rfpeptides}"
CONDA_ENV_FA="${CONDA_ENV_FA:-rfpeptides_pyrosetta}"
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

ROOT="${ROOT}"
MPNN=$ROOT/repos/ProteinMPNN
PY="${CONDA_BASE}/envs/${CONDA_ENV}/bin/python"
NUM_SEQ=${NUM_SEQ:-8}
TEMP=${TEMP:-0.1}
SEED=${SEED:-37}
ONLY=${1:-all}

TPL_DIR=$ROOT/outputs/templated_stage2      # 残基名已模板化的 PDB
SPEC_DIR=$ROOT/outputs/mpnn_fixed_specs     # fixed_positions jsonl
OUT_ROOT=$ROOT/outputs/mpnn_fixed           # ProteinMPNN 输出

mkdir -p "$TPL_DIR" "$SPEC_DIR" "$OUT_ROOT"
cd "$MPNN" || exit 1

echo "== 检查依赖 =="
$PY - <<'PY'
import torch, numpy
print(f"  torch {torch.__version__}  cuda={torch.cuda.is_available()}")
print(f"  numpy {numpy.__version__}")
PY

# ---- 收集骨架来源目录 ----
SRC_DIRS=()
case "$ONLY" in
  all)    SRC_DIRS=("$ROOT/outputs/templated_cyclic" "$ROOT/outputs/templated_linear") ;;
  cyclic) SRC_DIRS=("$ROOT/outputs/templated_cyclic") ;;
  linear) SRC_DIRS=("$ROOT/outputs/templated_linear") ;;
  *) echo "用法: $0 [all|cyclic|linear]"; exit 2 ;;
esac

TOTAL=0
for d in "${SRC_DIRS[@]}"; do
    [ -d "$d" ] || continue
    n=$(find "$d" -maxdepth 1 -name '*.pdb' | wc -l)
    echo "  $d -> $n 条骨架"
    TOTAL=$((TOTAL + n))
done
if [ "$TOTAL" -eq 0 ]; then
    echo "未找到骨架 PDB, 请先运行 scripts/07_run_template_baseline.sh"; exit 2
fi

FAILED=0
for SRC in "${SRC_DIRS[@]}"; do
    [ -d "$SRC" ] || continue
    MODE=$(basename "$SRC" | sed 's/^templated_//')

    for pdb in $(find "$SRC" -maxdepth 1 -name '*.pdb' | sort); do
        name=$(basename "$pdb" .pdb)
        # 两个产线的 design 名可能重复, 加模式前缀消歧
        tag="${MODE}_${name}"
        tpl_pdb="$TPL_DIR/$tag.pdb"
        spec_json="$SPEC_DIR/$tag.jsonl"
        outdir="$OUT_ROOT/$tag"
        mkdir -p "$outdir"

        # ---- 残基名模板化 + 生成 fixed_positions jsonl ----
        $PY - "$pdb" "$tpl_pdb" "$spec_json" "$tag" <<'PY'
import json, sys

src, dst, spec_path, tag = sys.argv[1:5]

# 按出现顺序收集链 A 的残基键 (resseq, icode), 只认 ATOM 记录
order, seen = [], set()
with open(src) as fh:
    for line in fh:
        if line.startswith("ATOM") and line[21] == "A":
            key = (line[22:26], line[26])
            if key not in seen:
                seen.add(key)
                order.append(key)

L = len(order)
if L < 16:
    sys.exit(f"[{tag}] 骨架链 A 只有 {L} 个残基, 少于 16, 跳过")

# 位置 -> 目标残基名 (1-based)
pos2name = {1: "GLY", 2: "GLY", 3: "CYS", L: "CYS"}
key2pos = {k: i + 1 for i, k in enumerate(order)}

changed = set()
with open(src) as fh, open(dst, "w") as out:
    for line in fh:
        if line.startswith("ATOM") and line[21] == "A":
            key = (line[22:26], line[26])
            pos = key2pos.get(key)
            if pos in pos2name:
                # PDB 残基名位于第 18-20 列 (0-indexed 17:20)
                line = line[:17] + f"{pos2name[pos]:>3}" + line[20:]
                changed.add(pos)
        out.write(line)

missing = set(pos2name) - changed
if missing:
    sys.exit(f"[{tag}] 模板化失败, 未改写位置: {sorted(missing)}")

fixed = {"A": [1, 2, 3, L]}
with open(spec_path, "w") as fh:
    # 必须单行, protein_mpnn_run.py 逐行 json.loads
    fh.write(json.dumps({tag: fixed}) + "\n")

print(f"  [{tag}] L={L} N={L-4} 模板位点=1,2,3,{L} -> {sorted(changed)}")
PY

        if [ ! -f "$tpl_pdb" ]; then
            echo "  [$tag] 模板化失败, 跳过"; FAILED=$((FAILED + 1)); continue
        fi

        echo "-- [$tag] ProteinMPNN 定长设计 --"
        $PY protein_mpnn_run.py \
            --pdb_path "$tpl_pdb" \
            --pdb_path_chains A \
            --path_to_model_weights "$MPNN/soluble_model_weights" \
            --model_name v_48_020 \
            --num_seq_per_target "$NUM_SEQ" \
            --sampling_temp "$TEMP" \
            --batch_size 1 \
            --seed "$SEED" \
            --fixed_positions_jsonl "$spec_json" \
            --omit_AAs C \
            --out_folder "$outdir" \
            2>&1 | tail -8

        fa="$outdir/seqs/$tag.fa"
        if [ -f "$fa" ]; then
            echo "  OK -> $fa"
        else
            echo "  FAIL 未生成 fasta: $fa"; FAILED=$((FAILED + 1))
        fi
        echo
    done
done

echo "=============================================================="
echo "== 汇总: 失败 $FAILED 条 =="
find "$OUT_ROOT" -name "*.fa" | sort
echo
echo "== 首条 fasta 预览 (应可见 GGC 开头 / C 结尾 的 designed 序列) =="
FIRST=$(find "$OUT_ROOT" -name '*.fa' | sort | head -1)
[ -n "$FIRST" ] && head -6 "$FIRST"
exit $([ "$FAILED" -eq 0 ] && echo 0 || echo 1)
