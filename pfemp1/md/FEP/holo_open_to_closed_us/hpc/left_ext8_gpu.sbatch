#!/usr/bin/env bash
#SBATCH -J ext8_us
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH --array=1-8%4
#SBATCH --no-requeue
#SBATCH -o logs/ext8_%A_%a.out
#SBATCH -e logs/ext8_%A_%a.err

# 8-window left extension along inputs/string_iter_16_ext25.csv (w_m1..w_m4 at
# s4 = -0.08, -0.16, -0.24, -0.32 nm backward from w01 along the w01->w21 tangent):
#   Tasks 1..4 : apo  (6D string US, writes into apo_open_to_closed_us/05-string_us/windows/w_mX)
#   Tasks 5..8 : holo (4D pocket-only US, writes into holo_open_to_closed_us/02-windows/w_mX)
#
# Each task runs 200 ps pull-in seeding (k = 2000) from w01/us.gro, then 10 ns production
# (k = 1000) and exports PBC-centered us_protein_51f.pdb (r 648-678).
# Fits inside axshort (<= 2 hr) and runs at %4 concurrent A100s (~2.5 hr total walltime).
#
# Usage (from pfemp1/md/FEP/holo_open_to_closed_us):
#   mkdir -p logs
#   sbatch hpc/left_ext8_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/left_ext8_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

APO_DIR="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '..', 'apo_open_to_closed_us')))")"
EXT_CSV="${RUN_DIR}/inputs/string_iter_16_ext25.csv"
TID="${SLURM_ARRAY_TASK_ID}"

if [[ "${TID}" -ge 1 ]] && [[ "${TID}" -le 4 ]]; then
    SYS="apo"
    WIN_ID="w_m${TID}"
    TOPOL="${APO_DIR}/03-manual_us/windows/w01/topol.top"
    NDX="${APO_DIR}/03-manual_us/windows/w01/index_multicv.ndx"
    START_GRO="${APO_DIR}/05-string_us/windows/w01/us.gro"
    OUT_DIR="${APO_DIR}/05-string_us/windows/${WIN_ID}"
    STAMP_PY="${APO_DIR}/scripts/string_stsm.py"
    TMPL_US="${APO_DIR}/mdp/string_us_10ns.mdp"
    TMPL_SEED="${TMPL_US}"
    K_FLAG="--k_relax"
elif [[ "${TID}" -ge 5 ]] && [[ "${TID}" -le 8 ]]; then
    SYS="holo"
    IDX=$((TID - 4))
    WIN_ID="w_m${IDX}"
    TOPOL="${RUN_DIR}/../../pilot5_20ns/DP4_15715__hb3var03_native_1_719/00-prep/topol.top"
    NDX="${RUN_DIR}/00-prep/index_holo_cv.ndx"
    START_GRO="${RUN_DIR}/02-windows/w01/us.gro"
    OUT_DIR="${RUN_DIR}/02-windows/${WIN_ID}"
    STAMP_PY="${RUN_DIR}/scripts/build_holo_cv_index.py"
    TMPL_SEED="${RUN_DIR}/mdp/holo_seed_200ps.mdp"
    TMPL_US="${RUN_DIR}/mdp/holo_us_10ns.mdp"
    K_FLAG="--k_pocket"
else
    echo "Unexpected SLURM_ARRAY_TASK_ID=${TID} (expected 1..8)" >&2
    exit 1
fi

for req in "${EXT_CSV}" "${TOPOL}" "${NDX}" "${START_GRO}" "${STAMP_PY}" "${TMPL_SEED}" "${TMPL_US}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file for ${SYS}/${WIN_ID}: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"
cd "${OUT_DIR}"

echo "HOST=$(hostname)  TASK=${TID}  SYS=${SYS}  WIN_ID=${WIN_ID}"
echo "TOPOL=${TOPOL}  START_GRO=${START_GRO}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

# Stage A: 200 ps pull-in seeding at k = 2000 from w01/us.gro
if [[ ! -f seed.gro ]]; then
    if [[ ! -f seed.tpr ]]; then
        python3 "${STAMP_PY}" stamp \
            --template "${TMPL_SEED}" \
            --string_csv "${EXT_CSV}" \
            --win_id "${WIN_ID}" \
            "${K_FLAG}" 2000.0 \
            --out_mdp seed.mdp
        if [[ "${SYS}" == "apo" ]]; then
            # Shorten 10 ns apo template to 200 ps (100000 steps) for pull-in seeding
            python3 -c "
from pathlib import Path
p = Path('seed.mdp')
t = p.read_text()
assert 'nsteps                  = 5000000' in t, 'Unexpected nsteps line in apo template'
p.write_text(t.replace('nsteps                  = 5000000', 'nsteps                  = 100000', 1))
"
        fi
        run_gmx grompp \
            -f seed.mdp \
            -c "${START_GRO}" \
            -p "${TOPOL}" \
            -n "${NDX}" \
            -o seed.tpr \
            -maxwarn 2
    fi
    run_gmx mdrun -v -deffnm seed -cpi seed.cpt \
        -px seed_pullx.xvg -pf seed_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

# Stage B: 10 ns umbrella production at k = 1000
if [[ ! -f us.gro ]]; then
    if [[ ! -f us.tpr ]]; then
        python3 "${STAMP_PY}" stamp \
            --template "${TMPL_US}" \
            --string_csv "${EXT_CSV}" \
            --win_id "${WIN_ID}" \
            "${K_FLAG}" 1000.0 \
            --out_mdp us.mdp
        run_gmx grompp \
            -f us.mdp \
            -c seed.gro \
            -p "${TOPOL}" \
            -n "${NDX}" \
            -o us.tpr \
            -maxwarn 2
    fi
    run_gmx mdrun -v -deffnm us -cpi us.cpt \
        -px us_pullx.xvg -pf us_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Left-extension US throughput (${SYS}/${WIN_ID}) ==="
grep -E "Performance:" "${OUT_DIR}/us.log" || true

# Export PBC-centered 51-frame protein trajectory centered on unique Chain A EB/EBS pocket
if [[ ! -f us_protein_51f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f us.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv \
        -s us.tpr -f us.xtc -n index_pbc.ndx \
        -pbc mol -center -ur compact -skip 10 -o us_protein_51f.pdb
fi

date
echo "Left-extension US complete for ${SYS}/${WIN_ID}."
