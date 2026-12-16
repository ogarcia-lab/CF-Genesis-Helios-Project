#!/usr/bin/env bash
#SBATCH -J af3_nat_cplx
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --no-requeue
#SBATCH -o logs/af3_native_cplx_%j.out
#SBATCH -e logs/af3_native_cplx_%j.err

# Stage 2 (GPU): Fold System 5 complex (719-aa HB3VAR03 NTS-DBLalpha-CIDRalpha1.4 + 103-aa DP4_15715)
# with cached Chain A MSA/templates and MSA-free Chain B (3 seeds x 5 samples = 15 models), then run QC.
#
# Usage (from pfemp1/md/pilot5_20ns, after stage1_native_msa.sbatch completes):
#   sbatch af3_native/hpc/stage2_native_complex.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch af3_native/hpc/stage2_native_complex.sbatch <pilot5_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"
NAT_DIR="${RUN_DIR}/af3_native"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

IN_DIR="${NAT_DIR}/05_af3/inputs/complex"
OUT_DIR="${NAT_DIR}/05_af3/outputs/complex"
WORK_TMP="/tmp/af3_nat_cplx_${SLURM_JOB_ID:-$$}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs" "${WORK_TMP}/xla_cache"
trap 'rm -rf "${WORK_TMP}"' EXIT
export TMPDIR="${WORK_TMP}"
export SINGULARITYENV_TMPDIR="${WORK_TMP}"
export SINGULARITYENV_XLA_CACHE_DIR="${WORK_TMP}/xla_cache"
export SINGULARITYENV_JAX_COMPILATION_CACHE_DIR="${WORK_TMP}/xla_cache"

EXTRA_AF3_ARGS=()
if [[ "${SLURM_JOB_PARTITION:-}" == *v100* ]]; then
    export SINGULARITYENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"
    EXTRA_AF3_ARGS+=(--flash_attention_implementation xla)
fi

ls "${IN_DIR}"/*.json >/dev/null 2>&1 || {
    echo "Missing complex JSON in ${IN_DIR} -- run stage1_native_msa.sbatch first" >&2
    exit 1
}

date
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir  "${IN_DIR}" \
        --model_dir  "${MODEL_DIR}" \
        --db_dir     "${DB_DIR}" \
        --output_dir "${OUT_DIR}" \
        --norun_data_pipeline \
        --num_diffusion_samples 5 \
        "${EXTRA_AF3_ARGS[@]+"${EXTRA_AF3_ARGS[@]}"}"
date

python3 "${NAT_DIR}/scripts/qc_native_af3.py" \
    --out_dir "${OUT_DIR}/dp4-15715__hb3var03-1-719" \
    --qc_csv  "${RUN_DIR}/06_metrics/native_af3_qc.csv"

echo "Stage 2 native AF3 complex + QC complete."
