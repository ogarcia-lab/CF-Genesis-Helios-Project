#!/usr/bin/env bash
#SBATCH -J af3_nat_msa
#SBATCH -p compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH -t 6:00:00
#SBATCH --no-requeue
#SBATCH -o logs/af3_native_msa_%j.out
#SBATCH -e logs/af3_native_msa_%j.err

# Stage 1 (CPU): Build AF3 MSA + pre-cutoff templates once (--norun_inference) for the
# 719-aa HB3VAR03 NTS-DBLalpha-CIDRalpha1.4 headgroup.
#
# Usage (from pfemp1/md/pilot5_20ns):
#   mkdir -p logs
#   sbatch af3_native/hpc/stage1_native_msa.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch af3_native/hpc/stage1_native_msa.sbatch <pilot5_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"
NAT_DIR="${RUN_DIR}/af3_native"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

IN_DIR="${NAT_DIR}/inputs/antigen"
OUT_DIR="${NAT_DIR}/05_af3/msa"
WORK_TMP="/tmp/af3_nat_msa_${SLURM_JOB_ID:-$$}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs" "${WORK_TMP}"
trap 'rm -rf "${WORK_TMP}"' EXIT
export TMPDIR="${WORK_TMP}"
export SINGULARITYENV_TMPDIR="${WORK_TMP}"

ls "${IN_DIR}"/*.json >/dev/null 2>&1 || {
    echo "Missing antigen JSON in ${IN_DIR}" >&2
    exit 1
}

date
singularity exec \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir  "${IN_DIR}" \
        --model_dir  "${MODEL_DIR}" \
        --db_dir     "${DB_DIR}" \
        --output_dir "${OUT_DIR}" \
        --norun_inference
date

DATA_JSON="${OUT_DIR}/hb3var03_1_719__antigen/hb3var03_1_719__antigen_data.json"
python3 "${NAT_DIR}/scripts/build_native_complex_json.py" \
    --antigen_data_json "${DATA_JSON}" \
    --out_json "${NAT_DIR}/05_af3/inputs/complex/dp4-15715__hb3var03-1-719.json"

echo "Stage 1 native MSA + complex JSON ready."
