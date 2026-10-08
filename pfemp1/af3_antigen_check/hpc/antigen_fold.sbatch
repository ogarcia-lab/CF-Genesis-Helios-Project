#!/usr/bin/env bash
#SBATCH -J af3_antigen_fold
#SBATCH -p gpu-v100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH -o logs/antigen_fold_%A_%a.out
#SBATCH -e logs/antigen_fold_%A_%a.err

# STAGE 2 of the antigen check: fold each CIDR variant alone, two ways, and compare.
#
# 8 CPUs / 64 GB is the known-good gpu-v100 shape (same as af3_breadth/hpc/af3_array.sbatch);
# gpu-v100 rejects more than 8 CPUs per GPU. Nothing here needs more, because the expensive
# database search already happened in stage 1 on `compute`.
#
# ONE array task per arm. BOTH run --norun_data_pipeline, so the inference path is byte-identical
# and the ONLY difference is what the input JSON carries:
#   task 1  current   unpairedMsa == pairedMsa == ">query\n<seq>", templates: []
#                     -- the pinned af3_breadth / af3_callouts38 convention. The CONTROL. It is
#                        EXPECTED TO FAIL (antigen pLDDT ~38). If it comes back well-folded then
#                        something differs from af3_callouts38 that we have not accounted for, and
#                        the right move is to stop and find it, not to proceed.
#   task 2  pipeline  the same sequences with the real MSA stage 1 found.
#
# Usage (from pfemp1/af3_antigen_check, after stage 1 + collect_msa_jsons.py):
#   sbatch --array=1-2 hpc/antigen_fold.sbatch $(pwd)
# Safe to resubmit: an arm whose output already holds CIFs is skipped.

set -euo pipefail

module load singularity
export SINGULARITYENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

RUN_DIR="${1:?usage: sbatch --array=1-2 hpc/antigen_fold.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

ARMS=(current pipeline_msa)
ARM="${ARMS[$(( SLURM_ARRAY_TASK_ID - 1 ))]}"

IN_DIR="${RUN_DIR}/05_af3/inputs/${ARM}"
OUT_DIR="${RUN_DIR}/05_af3/outputs/${ARM}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  ARM=${ARM}"
ls "${IN_DIR}"/*.json >/dev/null 2>&1 || {
    echo "no JSONs in ${IN_DIR}"
    [[ "${ARM}" == "pipeline_msa" ]] && echo "  -> run stage 1 (msa_search.sbatch) then collect_msa_jsons.py"
    exit 1; }
echo "jobs: $(ls "${IN_DIR}"/*.json | wc -l)"

if compgen -G "${OUT_DIR}/*/*.cif" > /dev/null 2>&1; then
    echo "output already present in ${OUT_DIR} -- nothing to do (delete it to force a re-run)"
    exit 0
fi

date
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${IN_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_data_pipeline \
        --num_diffusion_samples 1 \
        --flash_attention_implementation xla
date

echo "task ${SLURM_ARRAY_TASK_ID} (${ARM}) complete"
ls "${OUT_DIR}"
