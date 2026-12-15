#!/usr/bin/env bash
#SBATCH -J af3_c38_msa
#SBATCH -p compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH -t 6:00:00
#SBATCH --no-requeue
#SBATCH -o logs/stage3a_msa_%j.out
#SBATCH -e logs/stage3a_msa_%j.err

# Stage 3a (CPU): Run AlphaFold3 data pipeline once (--norun_inference) for HB3VAR03 CIDRalpha1.4.
# Generates cached unpairedMsa, pairedMsa, and pre-cutoff PDB templates for Chain A.
# Runs on `compute` (<= 8h -> cshort) so GPUs are never held idle during MSA/template search.
#
# Usage (from pfemp1/af3_callouts38_8vdl):
#   mkdir -p logs
#   sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch hpc/stage3a_antigen_msa.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

IN_DIR="${RUN_DIR}/05_af3/inputs/antigen"
OUT_DIR="${RUN_DIR}/05_af3/msa"
WORK_TMP="/tmp/af3_c38_msa_${SLURM_JOB_ID:-$$}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs" "${WORK_TMP}"
trap 'rm -rf "${WORK_TMP}"' EXIT
export TMPDIR="${WORK_TMP}"
export SINGULARITYENV_TMPDIR="${WORK_TMP}"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  CPUS=${SLURM_CPUS_PER_TASK:-?}"
echo "IN=${IN_DIR}  OUT=${OUT_DIR}  TMPDIR=${TMPDIR}"
echo "DB_DIR=${DB_DIR}"
ls -ld "${DB_DIR}"/* 2>/dev/null || true
if [[ -d "${DB_DIR}/mmcif_files" ]]; then
    echo "Checking if 8vdl.cif exists in ${DB_DIR}/mmcif_files:"
    ls -l "${DB_DIR}/mmcif_files/8vdl.cif"* 2>/dev/null || echo "  8vdl.cif not present in ${DB_DIR}/mmcif_files"
fi

ls "${IN_DIR}"/*.json >/dev/null 2>&1 || {
    echo "No antigen JSON in ${IN_DIR} -- run python3 scripts/emit_stage3a_antigen.py first"
    exit 1
}

date
singularity exec \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${IN_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_inference
date

DATA_JSON="${OUT_DIR}/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json"
python3 "${RUN_DIR}/scripts/qc_stage3a_antigen.py" \
    --antigen_data_json "${DATA_JSON}" \
    --target_fasta      "${RUN_DIR}/inputs/target_cidra1_4.fasta" \
    --residue_map       "${RUN_DIR}/inputs/residue_map.json" \
    --crystal_pdb       "${RUN_DIR}/../data/8VDL.pdb"

echo "Stage 3a MSA complete: ${DATA_JSON}"
