#!/usr/bin/env bash
#SBATCH -J holo_seed
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH --no-requeue
#SBATCH -o logs/holo_seed_%j.out
#SBATCH -e logs/holo_seed_%j.err

# Sequential 21-window seeding for 4D pocket-only holo umbrella sampling
# on intact HB3VAR03 1-719 + DP4_15715 (Chain B, 103 aa).
#
# Chains w01 -> w02 -> ... -> w21 (200 ps each, k_pocket = 2000 kJ/mol/nm^2),
# restraining only the 4 pocket CVs while monitoring DBLalpha and binder passively.
# Idempotent: skips any window whose 01-seeds/wXX/seed.gro already exists.
#
# Usage (from pfemp1/md/FEP/holo_open_to_closed_us):
#   sbatch hpc/holo_seed_gpu.sbatch $(pwd) [TOPOL_TOP] [START_GRO] [K_SEED=2000.0]

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/holo_seed_gpu.sbatch <run_dir> [TOPOL_TOP] [START_GRO] [K_SEED]}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

DEFAULT_SYS="${RUN_DIR}/../../pilot5_20ns/DP4_15715__hb3var03_native_1_719"
TOPOL_ARG="${2:-${DEFAULT_SYS}/00-prep/topol.top}"
START_ARG="${3:-${DEFAULT_SYS}/02-MD/prod.gro}"
K_SEED="${4:-2000.0}"

TOPOL_TOP="$(python3 -c "import os; p='${TOPOL_ARG}'; print(os.path.abspath(p if os.path.isabs(p) else os.path.join('${RUN_DIR}', p)))")"
START_GRO="$(python3 -c "import os; p='${START_ARG}'; print(os.path.abspath(p if os.path.isabs(p) else os.path.join('${RUN_DIR}', p)))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

CV_PY="${RUN_DIR}/scripts/build_holo_cv_index.py"
STRING_CSV="${RUN_DIR}/inputs/string_iter_16.csv"
TMPL_MDP="${RUN_DIR}/mdp/holo_seed_200ps.mdp"
PREP_DIR="${RUN_DIR}/00-prep"
PREP_NDX="${PREP_DIR}/index_holo_cv.ndx"

for req in "${TOPOL_TOP}" "${START_GRO}" "${CV_PY}" "${STRING_CSV}" "${TMPL_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${PREP_DIR}" "${RUN_DIR}/01-seeds" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  K_SEED=${K_SEED}"
echo "TOPOL_TOP=${TOPOL_TOP}"
echo "START_GRO=${START_GRO}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

if [[ ! -f "${PREP_NDX}" ]]; then
    BASE_NDX="${PREP_DIR}/index_base.ndx"
    printf "q\n" | run_gmx make_ndx -f "${START_GRO}" -o "${BASE_NDX}"
    python3 "${CV_PY}" build \
        --gro "${START_GRO}" \
        --in_ndx "${BASE_NDX}" \
        --out_ndx "${PREP_NDX}"
fi

PREV_GRO="${START_GRO}"
for i in $(seq 1 21); do
    WIN_ID="$(printf "w%02d" "${i}")"
    WDIR="${RUN_DIR}/01-seeds/${WIN_ID}"
    mkdir -p "${WDIR}"
    if [[ -f "${WDIR}/seed.gro" ]]; then
        echo "Skipping ${WIN_ID}: seed.gro already exists."
        PREV_GRO="${WDIR}/seed.gro"
        continue
    fi
    echo "=== Seeding ${WIN_ID} from ${PREV_GRO} ==="
    cd "${WDIR}"
    if [[ ! -f seed.tpr ]]; then
        python3 "${CV_PY}" stamp \
            --template "${TMPL_MDP}" \
            --string_csv "${STRING_CSV}" \
            --win_id "${WIN_ID}" \
            --k_pocket "${K_SEED}" \
            --out_mdp seed.mdp
        run_gmx grompp \
            -f seed.mdp \
            -c "${PREV_GRO}" \
            -p "${TOPOL_TOP}" \
            -n "${PREP_NDX}" \
            -o seed.tpr \
            -maxwarn 2
    fi
    run_gmx mdrun -v -deffnm seed -cpi seed.cpt \
        -px seed_pullx.xvg -pf seed_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
    PREV_GRO="${WDIR}/seed.gro"
done

echo ""
echo "=== Final frame CV summary across 01-seeds/w01..w21 (nm) ==="
printf "%-5s %10s %10s %10s %11s %12s\n" "win" "d_turn_ch3" "d_ebsN_ch1" "d_dbl_ch1" "d_binder_eb" "d_binder_dbl"
for i in $(seq 1 21); do
    WIN_ID="$(printf "w%02d" "${i}")"
    PX="${RUN_DIR}/01-seeds/${WIN_ID}/seed_pullx.xvg"
    if [[ -f "${PX}" ]]; then
        awk -v w="${WIN_ID}" '!/^[#@]/ && NF>=9 {c1=$2; c2=$3; c5=$6; c7=$8; c8=$9} END {printf "%-5s %10.4f %10.4f %10.4f %11.4f %12.4f\n", w, c1, c2, c5, c7, c8}' "${PX}"
    else
        printf "%-5s %10s\n" "${WIN_ID}" "MISSING"
    fi
done

date
echo "Holo 21-window seeding complete."
