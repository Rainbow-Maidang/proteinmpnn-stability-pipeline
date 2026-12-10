#!/bin/bash
# ==============================================================================
# ProteinMPNN 定点稳定性/可溶性改造一键管线脚本
# 用法示例：
#   bash scripts/01_run_mpnn_pipeline.sh \
#       /data/wzt/software/ProteinMPNN \
#       example_data \
#       3RGK \
#       A \
#       "39 42 43 45 64 67 68 71 72 89 92 93 97 99 104 107 138" \
#       60 \
#       0.1 \
#       outputs_3RGK
# ==============================================================================

set -euo pipefail  # 工程规范：只要中间任何一步报错，立刻停止，绝不带着错误往下跑

MPNN_DIR=$1          # ProteinMPNN 软件所在目录
INPUT_DIR=$2         # 存放输入 PDB 的文件夹
PDB_NAME=$3          # PDB 文件名（不含 .pdb 后缀，如 3RGK）
CHAIN=$4             # 要设计的链（如 A）
FIXED_POS=$5         # 要锁定的功能位点编号（空格隔开，如 "39 42 43 ..."）
NUM_SEQS=${6:-60}    # 生成序列条数（默认 60）
TEMP=${7:-0.1}       # 采样温度（默认 0.1）
OUT_DIR=${8:-outputs}# 输出总文件夹（默认 outputs）

# 可选工业级开关：设为 1 可强制使用 SolubleMPNN 或禁用半胱氨酸
USE_SOLUBLE=${USE_SOLUBLE:-0}
OMIT_CYS=${OMIT_CYS:-0}
GPU_ID=${GPU_ID:-""} # 默认空字符串=安全CPU模式；想用0号卡运行时加 GPU_ID=0

mkdir -p "${OUT_DIR}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo ">>> [1/5] 正在解析输入 PDB 结构..."
python "${MPNN_DIR}/helper_scripts/parse_multiple_chains.py" \
    --input_path "${INPUT_DIR}" \
    --output_path "${OUT_DIR}/parsed_pdbs.jsonl"

echo ">>> [2/5] 正在指定设计链 (${CHAIN})..."
python "${MPNN_DIR}/helper_scripts/assign_fixed_chains.py" \
    --input_path "${OUT_DIR}/parsed_pdbs.jsonl" \
    --output_path "${OUT_DIR}/assigned_pdbs.jsonl" \
    --chain_list "${CHAIN}"

echo ">>> [3/5] 正在锁定功能位点 (${FIXED_POS})..."
python "${MPNN_DIR}/helper_scripts/make_fixed_positions_dict.py" \
    --input_path "${OUT_DIR}/parsed_pdbs.jsonl" \
    --output_path "${OUT_DIR}/fixed_pdbs.jsonl" \
    --chain_list "${CHAIN}" \
    --position_list "${FIXED_POS}"

EXTRA_ARGS=""
if [ "${USE_SOLUBLE}" -eq 1 ]; then
    EXTRA_ARGS="${EXTRA_ARGS} --use_soluble_model"
fi
if [ "${OMIT_CYS}" -eq 1 ]; then
    EXTRA_ARGS="${EXTRA_ARGS} --omit_AA C"
fi

echo ">>> [4/5] 正在运行 ProteinMPNN 生成 ${NUM_SEQS} 条序列 (T=${TEMP})..."
CUDA_VISIBLE_DEVICES="${GPU_ID}" python "${MPNN_DIR}/protein_mpnn_run.py" \
    --jsonl_path "${OUT_DIR}/parsed_pdbs.jsonl" \
    --chain_id_jsonl "${OUT_DIR}/assigned_pdbs.jsonl" \
    --fixed_positions_jsonl "${OUT_DIR}/fixed_pdbs.jsonl" \
    --out_folder "${OUT_DIR}" \
    --num_seq_per_target "${NUM_SEQS}" \
    --sampling_temp "${TEMP}" \
    --seed 37 \
    --batch_size 1 \
    ${EXTRA_ARGS}

echo ">>> [5/5] 正在执行固定位点自动质检与 FASTA 拆分..."
python "${SCRIPT_DIR}/02_clean_and_check.py" \
    --fa_path "${OUT_DIR}/seqs/${PDB_NAME}.fa" \
    --pdb_name "${PDB_NAME}" \
    --fixed_pos "${FIXED_POS}" \
    --out_dir "${OUT_DIR}"

echo "=== 管线全部完成！可直接将 ${OUT_DIR}/af2_split_fastas 送入 ColabFold / AF2 验证 ==="