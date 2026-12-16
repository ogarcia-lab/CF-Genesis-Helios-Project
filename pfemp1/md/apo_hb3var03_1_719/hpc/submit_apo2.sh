#!/usr/bin/env bash
# Submit Stage 1 (CPU prep + EM) followed by Stage 2 (GPU equi + 50 ns production) via Slurm
# --dependency=afterok without self-requeuing or scrontab. Run this from pfemp1/md/apo_hb3var03_1_719.

set -euo pipefail

RUN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "${RUN_DIR}/logs"

PREP_JOB="$(sbatch --parsable "${RUN_DIR}/hpc/md_apo_prep_cpu.sbatch" "${RUN_DIR}")"
GPU_JOB="$(sbatch --parsable --dependency="afterok:${PREP_JOB}" "${RUN_DIR}/hpc/md_apo_equi_prod_gpu.sbatch" "${RUN_DIR}")"

echo "Submitted Stage 1 (CPU prep + EM):  ${PREP_JOB}"
echo "Submitted Stage 2 (GPU equi + MD):  ${GPU_JOB} (afterok:${PREP_JOB})"
echo "Monitor with: squeue -u ${USER}"
