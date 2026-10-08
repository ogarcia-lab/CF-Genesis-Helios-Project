#!/usr/bin/env bash
#SBATCH -J af3_msa_search
#SBATCH -p compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH -t 24:00:00
#SBATCH -o logs/msa_search_%j.out
#SBATCH -e logs/msa_search_%j.err

# STAGE 1 of the antigen check: build a real MSA for each CIDR variant. No GPU, no folding.
#
# Why this is its own job on `compute` rather than part of the fold:
#   - gpu-v100 caps allocations at 8 CPUs per GPU, and AF3's data pipeline is a CPU-bound database
#     search (jackhmmer / nhmmer). Asking for the CPUs it wants alongside a card is rejected
#     outright ("Job CPU count exceeded 8 CPUs/GPU").
#   - the search does not need a GPU at all, so holding one for hours would waste the scarcer
#     resource. `compute` has a 14-day limit and no such ratio constraint.
#   - the MSAs are REUSABLE. There are 6 variants; the eventual complex re-run is 38 x 6 = 228
#     pairs. Searching once per variant and injecting the result is ~38x less work than letting
#     each pair run its own pipeline, and it keeps every pair scored against an identical MSA --
#     which is what the original single-sequence convention was trying to achieve, by the wrong means.
#
# Output: <out>/<job name>/<job name>_data.json, each carrying the MSA AF3 found. Stage 2 folds
# those enriched JSONs directly.
#
# Usage (from pfemp1/af3_antigen_check):
#   mkdir -p logs
#   sbatch hpc/msa_search.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch hpc/msa_search.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

IN_DIR="${RUN_DIR}/05_af3/inputs/pipeline"      # the JSONs with NO msa/template fields
OUT_DIR="${RUN_DIR}/05_af3/msa"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  CPUS=${SLURM_CPUS_PER_TASK:-?}"
echo "IN=${IN_DIR}  OUT=${OUT_DIR}"
ls "${IN_DIR}"/*.json >/dev/null 2>&1 || { echo "no JSONs in ${IN_DIR} -- run emit_antigen_jsons.py first"; exit 1; }
echo "variants to search: $(ls "${IN_DIR}"/*.json | wc -l)"
date

# --norun_inference: data pipeline only. If this AF3 build does not accept the flag the run will
# fail immediately rather than silently folding -- check the error and fall back to running the
# full pipeline on `compute` without a GPU, which simply also produces the structures.
singularity exec \
    -B /home,/scratch,/tgen_labs,/ref_genomes \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${IN_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_inference

date
echo "MSA search complete. Enriched JSONs:"
find "${OUT_DIR}" -name '*_data.json' -exec ls -lh {} \;
echo
echo "Next: python3 scripts/collect_msa_jsons.py --msa_dir 05_af3/msa --out_dir 05_af3/inputs/pipeline_msa"
echo "      sbatch --array=1-2 hpc/antigen_fold.sbatch \$(pwd)"
