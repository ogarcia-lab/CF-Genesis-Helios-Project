#!/usr/bin/env bash
#SBATCH -J af3_breadth
#SBATCH -p gpu-v100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH -o logs/af3_breadth_%A_%a.out
#SBATCH -e logs/af3_breadth_%A_%a.err

# Minibinder x variant AF3 breadth screen -- self-emitting array runner.
# Each (binder, variant) pair is one AF3 two-chain prediction; we read interface ipTM.
#
# At the LX-vs-42-CIDR scale (~914k pairs) we do NOT pre-emit a million JSON files into one
# directory (slow to write, and re-globbing it on every task hammers the shared FS). Instead
# each task computes its own pair-index slice [START, START+CHUNK) and materializes only its
# ~100 JSONs from the two small input lists (binders.csv, panel.fasta), then folds them in ONE
# container launch (--input_dir) so the model loads once and the GPU stays busy.
#
# gpu-v100 needs the XLA flag + --flash_attention_implementation xla (no triton on cc 7.x).
#
# Usage (run from the breadth run dir = pfemp1/af3_breadth):
#   mkdir -p logs
#   NP=$(python3 -c "import csv;print(sum(1 for _ in csv.reader(open('inputs/binders.csv')))-1)")   # binders
#   NV=$(grep -c '^>' inputs/variants/panel.fasta)                                                  # variants
#   N=$(( (NP*NV + 99) / 100 ))
#   sbatch --array=1-$N%50 hpc/af3_array.sbatch $(pwd)
# (submit_breadth.sh does all of this for you.) Safe to resubmit: a pair is skipped if its
# output CIF (or _DONE flag) already exists.

set -euo pipefail

module load singularity
export SINGULARITYENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

RUN_DIR="${1:?usage: sbatch --array=1-N hpc/af3_array.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

BINDERS="${BINDERS:-${RUN_DIR}/inputs/binders.csv}"
PANEL="${PANEL:-${RUN_DIR}/inputs/variants/panel.fasta}"
SEED="${SEED:-1}"
EMIT="${RUN_DIR}/scripts/emit_af3_jsons.py"

OUT_ROOT="${RUN_DIR}/05_af3/outputs"
STAGE_ROOT="${RUN_DIR}/05_af3/_task_inputs"
mkdir -p "${OUT_ROOT}" "${STAGE_ROOT}" "${RUN_DIR}/logs"

CHUNK_SIZE=100
TASK_ID="${SLURM_ARRAY_TASK_ID}"
START=$(( (TASK_ID - 1) * CHUNK_SIZE ))     # 0-based pair index

echo "HOST=$(hostname)  TASK=${TASK_ID}  PAIR_SLICE=[${START}, ${START}+${CHUNK_SIZE})"

# 1. materialize just this task's JSONs from the two small lists (no global emit).
STAGE_DIR="${STAGE_ROOT}/task_${TASK_ID}"
rm -rf "${STAGE_DIR}"; mkdir -p "${STAGE_DIR}"
python3 "${EMIT}" \
    --binders  "${BINDERS}" \
    --variants "${PANEL}" \
    --out_dir  "${STAGE_DIR}" \
    --start    "${START}" \
    --count    "${CHUNK_SIZE}" \
    --seed     "${SEED}"

shopt -s nullglob
staged=( "${STAGE_DIR}"/*.json )
if [[ ${#staged[@]} -eq 0 ]]; then
    echo "No pairs for task ${TASK_ID} (past the end), exiting"; rm -rf "${STAGE_DIR}"; exit 0
fi

# 2. drop already-finished pairs (AF3 writes OUT_ROOT/<name lowercased>/; honor old _DONE too).
n_todo=0
for JSON_PATH in "${staged[@]}"; do
    PRED_ID="$(basename "${JSON_PATH}" .json)"   # already lowercase
    if compgen -G "${OUT_ROOT}/${PRED_ID}/"'*.cif' > /dev/null 2>&1 || [[ -f "${OUT_ROOT}/${PRED_ID}/_DONE" ]]; then
        rm -f "${JSON_PATH}"
    else
        n_todo=$((n_todo+1))
    fi
done
echo "TASK ${TASK_ID}: ${n_todo}/${#staged[@]} to fold; model loads once for the batch"
[[ ${n_todo} -eq 0 ]] && { echo "all already done"; rm -rf "${STAGE_DIR}"; exit 0; }

# 3. one container launch -> one model load -> all staged JSONs predicted.
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes \
    /tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${STAGE_DIR}" \
        --model_dir    /ref_genomes/alphafold/alphafold3/models \
        --db_dir       /ref_genomes/alphafold/alphafold3/ \
        --output_dir   "${OUT_ROOT}" \
        --norun_data_pipeline \
        --num_diffusion_samples 1 \
        --flash_attention_implementation xla

rm -rf "${STAGE_DIR}"
echo "Task ${TASK_ID} complete."
