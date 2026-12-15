#!/usr/bin/env bash
#SBATCH -J af3_c38_agqc
#SBATCH -p gpu-v100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH -o logs/stage3a_foldqc_%j.out
#SBATCH -e logs/stage3a_foldqc_%j.err

# Stage 3a (GPU QC): Fold the single HB3VAR03 CIDRalpha1.4 antigen using its cached MSA/templates
# and check pLDDT + CA-RMSD against crystal 8VDL Chain C before launching the 38 complexes.
#
# Usage (from pfemp1/af3_callouts38_8vdl):
#   sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)

set -euo pipefail

module load singularity
export SINGULARITYENV_XLA_FLAGS="--xla_disable_hlo_passes=custom-kernel-fusion-rewriter"

RUN_DIR="${1:?usage: sbatch hpc/stage3a_antigen_fold_qc.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

MSA_JSON="${RUN_DIR}/05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json"
OUT_DIR="${RUN_DIR}/05_af3/outputs/antigen_qc"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"

[[ -f "${MSA_JSON}" ]] || { echo "Missing ${MSA_JSON} -- run stage3a_antigen_msa.sbatch first"; exit 1; }

echo "HOST=$(hostname)  MSA_JSON=${MSA_JSON}"
date
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --json_path    "${MSA_JSON}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_data_pipeline \
        --num_diffusion_samples 5 \
        --flash_attention_implementation xla
date

python3 "${RUN_DIR}/scripts/qc_stage3a_antigen.py" \
    --antigen_data_json "${MSA_JSON}" \
    --target_fasta      "${RUN_DIR}/inputs/target_cidra1_4.fasta" \
    --residue_map       "${RUN_DIR}/inputs/residue_map.json" \
    --crystal_pdb       "${RUN_DIR}/../data/8VDL.pdb" \
    --fold_dir          "${OUT_DIR}/cidra1-4-hb3var03-hb3__antigen"
