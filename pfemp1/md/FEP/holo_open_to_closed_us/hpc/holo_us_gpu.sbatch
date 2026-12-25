#!/usr/bin/env bash
#SBATCH -J holo_us
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 6:00:00
#SBATCH --array=1-21%4
#SBATCH --no-requeue
#SBATCH -o logs/holo_us_%A_%a.out
#SBATCH -e logs/holo_us_%A_%a.err

# 21-window 4D pocket-only holo umbrella sampling on intact HB3VAR03 1-719 + DP4_15715.
# Restrains only the 4 pocket CVs (coord1..4) along inputs/string_iter_16.csv at k_pocket=1000
# kJ/mol/nm^2 (10 ns/window), leaving DBLalpha and the binder completely unrestrained (k=0).
# Throttled to 4 concurrent A100 GPUs (~1.5-2 hr/window -> ~8-11 hr total walltime).
#
# Usage (from pfemp1/md/FEP/holo_open_to_closed_us, after holo_seed_gpu.sbatch finishes):
#   sbatch hpc/holo_us_gpu.sbatch $(pwd) [K_POCKET=1000.0] [TOPOL_TOP]

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/holo_us_gpu.sbatch <run_dir> [K_POCKET] [TOPOL_TOP]}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

K_POCKET="${2:-1000.0}"
DEFAULT_SYS="${RUN_DIR}/../../pilot5_20ns/DP4_15715__hb3var03_native_1_719"
TOPOL_ARG="${3:-${DEFAULT_SYS}/00-prep/topol.top}"
TOPOL_TOP="$(python3 -c "import os; p='${TOPOL_ARG}'; print(os.path.abspath(p if os.path.isabs(p) else os.path.join('${RUN_DIR}', p)))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

CV_PY="${RUN_DIR}/scripts/build_holo_cv_index.py"
STRING_CSV="${RUN_DIR}/inputs/string_iter_16.csv"
TMPL_MDP="${RUN_DIR}/mdp/holo_us_10ns.mdp"
PREP_NDX="${RUN_DIR}/00-prep/index_holo_cv.ndx"
WIN_ID="$(printf "w%02d" "${SLURM_ARRAY_TASK_ID}")"
START_GRO="${RUN_DIR}/01-seeds/${WIN_ID}/seed.gro"
OUT_DIR="${RUN_DIR}/02-windows/${WIN_ID}"

for req in "${TOPOL_TOP}" "${PREP_NDX}" "${START_GRO}" "${CV_PY}" "${STRING_CSV}" "${TMPL_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file for ${WIN_ID}: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"
cd "${OUT_DIR}"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${SLURM_ARRAY_TASK_ID}  WIN_ID=${WIN_ID}"
echo "TOPOL_TOP=${TOPOL_TOP}  K_POCKET=${K_POCKET}  START_GRO=${START_GRO}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

if [[ ! -f us.tpr ]]; then
    python3 "${CV_PY}" stamp \
        --template "${TMPL_MDP}" \
        --string_csv "${STRING_CSV}" \
        --win_id "${WIN_ID}" \
        --k_pocket "${K_POCKET}" \
        --out_mdp us.mdp
    run_gmx grompp \
        -f us.mdp \
        -c "${START_GRO}" \
        -p "${TOPOL_TOP}" \
        -n "${PREP_NDX}" \
        -o us.tpr \
        -maxwarn 2
fi

if [[ ! -f us.gro ]]; then
    run_gmx mdrun -v -deffnm us -cpi us.cpt \
        -px us_pullx.xvg -pf us_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== 4D Holo US throughput (${WIN_ID}) ==="
grep -E "Performance:" "${OUT_DIR}/us.log" || true

# Export PBC-centered 51-frame protein trajectory centered on unique Chain A EB/EBS pocket
if [[ ! -f us_protein_51f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f us.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv \
        -s us.tpr -f us.xtc -n index_pbc.ndx \
        -pbc mol -center -ur compact -skip 10 -o us_protein_51f.pdb
fi

date
echo "4D Holo US complete for ${WIN_ID}."
