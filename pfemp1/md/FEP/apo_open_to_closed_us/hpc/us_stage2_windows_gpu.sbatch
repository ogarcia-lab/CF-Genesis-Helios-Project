#!/usr/bin/env bash
#SBATCH -J apo_us_win
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --array=1-20%4
#SBATCH --no-requeue
#SBATCH -o logs/us_win_%A_%a.out
#SBATCH -e logs/us_win_%A_%a.err

# Stage 2 (GPU): Run 10 ns restrained NPT umbrella window for w01..w20 along xi_core = dA - dB.
# Uses --array=1-20%4 to stay cleanly within the 8-GPU account ceiling.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us, after us_stage1_smd_gpu.sbatch completes):
#   sbatch hpc/us_stage2_windows_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/us_stage2_windows_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/windows_20.csv"
PREP_DIR="${RUN_DIR}/00-prep"
TOP_FILE="${PREP_DIR}/topol.top"
NDX_FILE="${PREP_DIR}/index_cv.ndx"

for req in "${MANIFEST}" "${TOP_FILE}" "${NDX_FILE}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required Stage 1 file: ${req}" >&2
        exit 1
    fi
done

TASK_ID="${SLURM_ARRAY_TASK_ID}"
WIN_ID="$(python3 - "${MANIFEST}" "${TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
print(rows[idx]["win_id"])
PY
)"

WIN_DIR="${RUN_DIR}/02-windows/${WIN_ID}"
for req in "${WIN_DIR}/init.gro" "${WIN_DIR}/us.mdp"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing Stage 1 seed output for ${WIN_ID}: ${req}" >&2
        exit 1
    fi
done

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${TASK_ID}  WIN_ID=${WIN_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

cd "${WIN_DIR}"
if [[ ! -f us.tpr ]]; then
    run_gmx grompp \
        -f us.mdp \
        -c init.gro \
        -p "${TOP_FILE}" \
        -n "${NDX_FILE}" \
        -o us.tpr \
        -maxwarn 1
fi
if [[ ! -f us.gro ]]; then
    run_gmx mdrun -v -deffnm us -cpi us.cpt \
        -px us_pullx.xvg -pf us_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Umbrella window throughput (${WIN_ID}) ==="
grep -E "Performance:" "${WIN_DIR}/us.log" || true

date
echo "Stage 2 umbrella window ${WIN_ID} complete."
