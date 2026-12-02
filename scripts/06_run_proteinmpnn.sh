#!/usr/bin/env bash
# =============================================================================
# ProteinMPNN 序列设计: 为 RFdiffusion 生成的 poly-Gly 环肽骨架赋序列
#
# 输入: outputs/baseline/diffused_binder_cyclic2_*.pdb
# 输出: outputs/mpnn/<design>/seqs/*.fa
#
# 设计要点:
#   1. 只设计新设计链 (A, 环肽), 固定受体链 B (GABARAP) -> --pdb_path_chains A
#   2. 环肽首尾相接, 用 --tied_positions_jsonl 把第1位与最后1位绑成同一位点,
#      使其采样同一氨基酸 (环化处化学等价)
#   3. 使用 soluble_model_weights (v_48_020), 环肽属可溶短肽场景
#   4. 每条骨架采样 8 条序列, sampling_temp=0.1 (官方推荐低温柔性)
#
# 用法: bash scripts/06_run_proteinmpnn.sh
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
IN_DIR=$ROOT/outputs/baseline
OUT_ROOT=$ROOT/outputs/mpnn
TIED_DIR=$ROOT/outputs/mpnn_tied
NUM_SEQ=8
TEMP=0.1

mkdir -p "$OUT_ROOT" "$TIED_DIR"
cd "$MPNN" || exit 1

echo "== 检查 ProteinMPNN 依赖 =="
$PY - <<'PY'
import torch, numpy
print(f"  torch {torch.__version__}  cuda={torch.cuda.is_available()}")
print(f"  numpy {numpy.__version__}")
PY

mapfile -t PDBS < <(ls "$IN_DIR"/*.pdb 2>/dev/null | grep -v traj)
if [ ${#PDBS[@]} -eq 0 ]; then
    echo "未找到骨架 PDB: $IN_DIR"; exit 2
fi
echo "== 待设计骨架 ${#PDBS[@]} 条 =="

for pdb in "${PDBS[@]}"; do
    name=$(basename "$pdb" .pdb)
    outdir="$OUT_ROOT/$name"
    mkdir -p "$outdir"

    # ---- 生成 tied_positions (jsonl): 环肽首尾同一位点 ----
    # ProteinMPNN 的 --tied_positions_jsonl 是"每行一个 JSON 对象"的 jsonl 格式,
    # 不是整体 JSON 文件; 写成整体 JSON 会报
    #   json.decoder.JSONDecodeError: Expecting property name enclosed in double quotes
    # 结构: {"<pdb_stem>": [{"A": [pos1, pos_n]}, ...]}
    # 位置是"链内 1-based 序号", tied_featurize 内部做 start_idx+pos-1
    tied_json="$TIED_DIR/${name}.jsonl"
    $PY - "$pdb" "$tied_json" <<'PY'
import json, os, sys
pdb_path, out_json = sys.argv[1], sys.argv[2]
resids, seen = [], set()
with open(pdb_path) as fh:
    for line in fh:
        if line.startswith("ATOM") and line[21] == "A":
            key = (int(line[22:26]), line[26].strip())
            if key not in seen:
                seen.add(key); resids.append(key)
n = len(resids)
stem = os.path.splitext(os.path.basename(pdb_path))[0]
tied = {stem: [{"A": [1, n]}]}
with open(out_json, "w") as fh:
    # 必须单行输出, 否则 json.loads 逐行解析会失败
    fh.write(json.dumps(tied) + "\n")
print(f"  tied(jsonl): chain A pos 1 <-> {n}  ({out_json})")
PY

    echo "-- [$name] ProteinMPNN 序列设计 --"
    $PY protein_mpnn_run.py \
        --pdb_path "$pdb" \
        --pdb_path_chains A \
        --path_to_model_weights "$MPNN/soluble_model_weights" \
        --model_name v_48_020 \
        --num_seq_per_target $NUM_SEQ \
        --sampling_temp $TEMP \
        --batch_size 1 \
        --seed 37 \
        --tied_positions_jsonl "$tied_json" \
        --out_folder "$outdir" \
        2>&1 | tail -12

    if [ -f "$outdir/seqs/${name}.fa" ]; then
        echo "  OK -> $outdir/seqs/${name}.fa"
    else
        echo "  WARN 未生成 fasta, 回退为不 tied 模式重试"
        $PY protein_mpnn_run.py \
            --pdb_path "$pdb" \
            --pdb_path_chains A \
            --path_to_model_weights "$MPNN/soluble_model_weights" \
            --model_name v_48_020 \
            --num_seq_per_target $NUM_SEQ \
            --sampling_temp $TEMP \
            --batch_size 1 --seed 37 \
            --out_folder "$outdir" \
            2>&1 | tail -8
    fi
    echo
done

echo "== 汇总 =="
find "$OUT_ROOT" -name "*.fa" | sort
echo
echo "== 首条 fasta 预览 =="
head -8 "$(find "$OUT_ROOT" -name '*.fa' | sort | head -1)" 2>/dev/null
