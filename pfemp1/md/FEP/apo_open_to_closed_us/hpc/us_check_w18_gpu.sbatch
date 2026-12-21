#!/usr/bin/env bash
#SBATCH -J apo_w18_chk
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --array=1-2
#SBATCH --no-requeue
#SBATCH -o logs/w18_check_%A_%a.out
#SBATCH -e logs/w18_check_%A_%a.err

# Diagnostic check (GPU, 2 parallel tasks): run 10 ns from the Stage 1 w18 seed (8.08 ns,
# xi_core near -0.59 nm) both unrestrained (task 1, k = 0 on all monitors) and restrained
# at the w18 umbrella window center (task 2, using 02-windows/w18/us.mdp). Writes outputs
# under 01b-w18_check/ so 02-windows/w18/ remains untouched.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us):
#   sbatch hpc/us_check_w18_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/us_check_w18_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

TOP_FILE="${RUN_DIR}/00-prep/topol.top"
NDX_FILE="${RUN_DIR}/00-prep/index_cv.ndx"
W18_GRO="${RUN_DIR}/02-windows/w18/init.gro"
W18_US_MDP="${RUN_DIR}/02-windows/w18/us.mdp"
UNRES_MDP="${RUN_DIR}/mdp/check_w18_unrestrained.mdp"

for req in "${TOP_FILE}" "${NDX_FILE}" "${W18_GRO}" "${W18_US_MDP}" "${UNRES_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

case "${SLURM_ARRAY_TASK_ID}" in
    1)
        MODE="w18_unrestrained"
        MDP_SRC="${UNRES_MDP}"
        ;;
    2)
        MODE="w18_restrained"
        MDP_SRC="${W18_US_MDP}"
        ;;
    *)
        echo "Unexpected SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID} (expected 1 or 2)" >&2
        exit 1
        ;;
esac

OUT_DIR="${RUN_DIR}/01b-w18_check/${MODE}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"
cp "${W18_GRO}" "${OUT_DIR}/init.gro"
cp "${MDP_SRC}" "${OUT_DIR}/check.mdp"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${SLURM_ARRAY_TASK_ID}  MODE=${MODE}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

cd "${OUT_DIR}"
if [[ ! -f check.tpr ]]; then
    run_gmx grompp \
        -f check.mdp \
        -c init.gro \
        -p "${TOP_FILE}" \
        -n "${NDX_FILE}" \
        -o check.tpr \
        -maxwarn 2
fi
if [[ ! -f check.gro ]]; then
    run_gmx mdrun -v -deffnm check -cpi check.cpt \
        -px check_pullx.xvg -pf check_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Diagnostic run throughput (${MODE}) ==="
grep -E "Performance:" "${OUT_DIR}/check.log" || true

# Export PBC-centered 101-frame protein trajectory for VMD and check_smd_geometry.py
if [[ ! -f check_protein_101f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f check.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv -s check.tpr -f check.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 5 -o check_protein_101f.pdb
fi

date
echo "Diagnostic run ${MODE} complete."
