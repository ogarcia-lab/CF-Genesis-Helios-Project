#!/usr/bin/env bash
# Submit Stage 1 (10 ns SMD + window seeding) followed by Stage 2 (20x 10 ns umbrella windows)
# via Slurm --dependency=afterok without self-requeuing or scrontab.
# Run from pfemp1/md/FEP/apo_open_to_closed_us.

set -euo pipefail

RUN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "${RUN_DIR}/logs"

SMD_JOB="$(sbatch --parsable "${RUN_DIR}/hpc/us_stage1_smd_gpu.sbatch" "${RUN_DIR}")"
US_JOB="$(sbatch --parsable --dependency="afterok:${SMD_JOB}" "${RUN_DIR}/hpc/us_stage2_windows_gpu.sbatch" "${RUN_DIR}")"

echo "Submitted Stage 1 (10 ns SMD + seeds):    ${SMD_JOB}"
echo "Submitted Stage 2 (20x 10 ns US windows): ${US_JOB} (afterok:${SMD_JOB})"
echo "Monitor with: squeue -u ${USER}"
