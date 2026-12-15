#!/usr/bin/env bash
#SBATCH -J af3_c38_8vdl
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --array=1-4%4
#SBATCH --no-requeue
#SBATCH -o logs/stage3b_complex_%A_%a.out
#SBATCH -e logs/stage3b_complex_%A_%a.err

# Stage 3b (GPU array): Fold 38 minibinder x HB3VAR03 CIDRalpha1.4 complexes with --norun_data_pipeline.
# Uses 3 model seeds x 5 diffusion samples per seed (15 models per complex).
# 38 complexes / CHUNK_SIZE 10 = 4 array tasks (%4 respects account GPU ceiling).
# Defaults to `gpu-a100` (ashort); if overridden with `-p gpu-v100`, XLA flags are enabled.
# Safe to resubmit: completed outputs are skipped, and scratch/caches stay on node-local /tmp.
#
# Usage (from pfemp1/af3_callouts38_8vdl, after build_stage3b_complex_jsons.py):
#   sbatch hpc/stage3b_complex_array.sbatch $(pwd)

set -euo pipefail

module load singularity

RUN_DIR="${1:?usage: sbatch hpc/stage3b_complex_array.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

IN_ROOT="${RUN_DIR}/05_af3/inputs/complexes"
MANIFEST="${RUN_DIR}/05_af3/inputs_manifest.csv"
OUT_ROOT="${RUN_DIR}/05_af3/outputs/complexes"

WORK_TMP="/tmp/af3_c38_${SLURM_ARRAY_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}"
STAGE_DIR="${WORK_TMP}/inputs"
mkdir -p "${OUT_ROOT}" "${RUN_DIR}/logs" "${STAGE_DIR}" "${WORK_TMP}/xla_cache"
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

[[ -f "${MANIFEST}" ]] || { echo "Missing ${MANIFEST} -- run build_stage3b_complex_jsons.py first"; exit 1; }

CHUNK_SIZE=10
TASK_ID="${SLURM_ARRAY_TASK_ID}"
START=$(( (TASK_ID - 1) * CHUNK_SIZE ))

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${TASK_ID}  SLICE=[${START}, $((START + CHUNK_SIZE)))  TMPDIR=${TMPDIR}"

N_TODO=$(python3 - "${MANIFEST}" "${IN_ROOT}" "${OUT_ROOT}" "${STAGE_DIR}" "${START}" "${CHUNK_SIZE}" <<'PY'
import csv, shutil, sys
from pathlib import Path

manifest, in_root, out_root, stage_dir = map(Path, sys.argv[1:5])
start, count = int(sys.argv[5]), int(sys.argv[6])

rows = sorted(csv.DictReader(manifest.open(newline="")), key=lambda r: r["pred_id"])
slice_rows = rows[start : start + count]
n_todo = 0
for r in slice_rows:
    pred_id = r["pred_id"]
    src = in_root / r["json_file"]
    if not src.exists():
        raise SystemExit(f"Missing input JSON: {src}")
    top_cif = out_root / pred_id / f"{pred_id}_model.cif"
    if top_cif.exists():
        continue
    shutil.copy2(src, stage_dir / src.name)
    n_todo += 1
print(n_todo)
PY
)

echo "TASK ${TASK_ID}: ${N_TODO} complexes to fold"
if [[ "${N_TODO}" -eq 0 ]]; then
    echo "All complexes in slice already complete; exiting."
    exit 0
fi

date
singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${STAGE_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_ROOT}" \
        --norun_data_pipeline \
        --num_diffusion_samples 5 \
        "${EXTRA_AF3_ARGS[@]+"${EXTRA_AF3_ARGS[@]}"}"
date

echo "Task ${TASK_ID} complete."
