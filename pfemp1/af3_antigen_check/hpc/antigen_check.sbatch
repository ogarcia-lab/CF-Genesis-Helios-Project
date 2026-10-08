#!/usr/bin/env bash
#SBATCH -J af3_antigen_check
#SBATCH -p gpu-v100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH -t 12:00:00
#SBATCH -o logs/antigen_check_%A_%a.out
#SBATCH -e logs/antigen_check_%A_%a.err

# Fold each CIDR variant ANTIGEN ALONE, two ways, and find out whether our AF3 recipe can fold the
# target at all. See ../README.md for why: in af3_callouts38 the antigen came back at median pLDDT
# 36-40 with 200+/252 residues under 50, which makes every interface measured against it worthless.
#
# ONE array task per recipe, so the two run concurrently and can be watched apart:
#   task 1  current   --norun_data_pipeline, single-sequence MSA, no templates.
#                     The pinned convention (af3_breadth / af3_callouts38). This is the CONTROL and
#                     is expected to FAIL -- if it does not reproduce the low pLDDT, the diagnosis
#                     is wrong and nothing downstream should be changed.
#   task 2  pipeline  AF3's own data pipeline: it searches the sequence DBs, builds the MSA and
#                     finds templates itself. This is the candidate fix.
#
# The resource ask is sized for task 2: the data pipeline is a CPU-bound DB search (jackhmmer /
# nhmmer) that runs BEFORE any GPU work, so this needs real CPUs and RAM as well as the card.
# Task 1 skips all of that and will finish in minutes -- its allocation is simply overkill, which
# is cheaper than maintaining two scripts.
#
# Usage (run from the run dir = pfemp1/af3_antigen_check):
#   mkdir -p logs
#   sbatch --array=1-2 hpc/antigen_check.sbatch $(pwd)
# Resubmitting is safe: a recipe whose output dir already holds CIFs is skipped.

set -euo pipefail

module load singularity
export SINGULARITYENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

RUN_DIR="${1:?usage: sbatch --array=1-2 hpc/antigen_check.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

RECIPES=(current pipeline)
RECIPE="${RECIPES[$(( SLURM_ARRAY_TASK_ID - 1 ))]}"

IN_DIR="${RUN_DIR}/05_af3/inputs/${RECIPE}"
OUT_DIR="${RUN_DIR}/05_af3/outputs/${RECIPE}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  RECIPE=${RECIPE}"
echo "IN=${IN_DIR}  OUT=${OUT_DIR}"
ls "${IN_DIR}"/*.json >/dev/null 2>&1 || { echo "no JSONs in ${IN_DIR} -- run emit_antigen_jsons.py first"; exit 1; }
echo "jobs: $(ls "${IN_DIR}"/*.json | wc -l)"

if compgen -G "${OUT_DIR}/*/*.cif" > /dev/null 2>&1; then
    echo "output already present in ${OUT_DIR} -- nothing to do (delete it to force a re-run)"
    exit 0
fi

# The ONLY difference between the two arms. Everything else is held identical on purpose, so the
# comparison isolates the data pipeline and nothing else.
EXTRA=()
if [[ "${RECIPE}" == "current" ]]; then
    EXTRA+=(--norun_data_pipeline)
fi

echo "running: ${RECIPE} ${EXTRA[*]:-<full data pipeline>}"
date

singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${IN_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --num_diffusion_samples 1 \
        --flash_attention_implementation xla \
        "${EXTRA[@]}"

date
echo "task ${SLURM_ARRAY_TASK_ID} (${RECIPE}) complete"
ls "${OUT_DIR}"
