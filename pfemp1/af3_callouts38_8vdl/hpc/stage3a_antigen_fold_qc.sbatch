#!/usr/bin/env bash
#SBATCH -J af3_c38_agqc
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH --no-requeue
#SBATCH -o logs/stage3a_foldqc_%j.out
#SBATCH -e logs/stage3a_foldqc_%j.err

# Stage 3a (GPU QC): Fold the single HB3VAR03 CIDRalpha1.4 antigen using its cached MSA/templates
# and check pLDDT + CA-RMSD against crystal 8VDL Chain C before launching the 38 complexes.
# Defaults to `gpu-a100` (<= 2h -> axshort). If overridden with `-p gpu-v100`, XLA flags are enabled.
#
# Usage (from pfemp1/af3_callouts38_8vdl):
#   sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch hpc/stage3a_antigen_fold_qc.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

MSA_JSON="${RUN_DIR}/05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json"
OUT_DIR="${RUN_DIR}/05_af3/outputs/antigen_qc"
WORK_TMP="/tmp/af3_c38_agqc_${SLURM_JOB_ID:-$$}"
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

[[ -f "${MSA_JSON}" ]] || { echo "Missing ${MSA_JSON} -- run stage3a_antigen_msa.sbatch first"; exit 1; }

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  MSA_JSON=${MSA_JSON}  TMPDIR=${TMPDIR}"
date
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --json_path    "${MSA_JSON}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_data_pipeline \
        --num_diffusion_samples 5 \
        "${EXTRA_AF3_ARGS[@]+"${EXTRA_AF3_ARGS[@]}"}"
date

python3 "${RUN_DIR}/scripts/qc_stage3a_antigen.py" \
    --antigen_data_json "${MSA_JSON}" \
    --target_fasta      "${RUN_DIR}/inputs/target_cidra1_4.fasta" \
    --residue_map       "${RUN_DIR}/inputs/residue_map.json" \
    --crystal_pdb       "${RUN_DIR}/../data/8VDL.pdb" \
    --fold_dir          "${OUT_DIR}/cidra1-4-hb3var03-hb3__antigen"
