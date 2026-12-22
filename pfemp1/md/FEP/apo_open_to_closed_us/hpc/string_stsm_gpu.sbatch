#!/usr/bin/env bash
#SBATCH -J apo_stsm
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 22:00:00
#SBATCH --no-requeue
#SBATCH -o logs/stsm_%j.out
#SBATCH -e logs/stsm_%j.err

# 6D Swarms-of-Trajectories String Method (STSM) for apo HB3VAR03 1-719 open <-> closed.
# Single resumable gpu-a100 job running N_ITERS iterations over w01..w21:
#   - Endpoints (w01 open, w21 closed) remain fixed in CV space.
#   - Each interior image (w02..w20) runs 100 ps harmonic relaxation toward the current
#     string center followed by M_SWARMS=10 unbiased 20 ps NPT trajectories (gen_vel = yes).
#   - At the end of each iteration, string_stsm.py averages swarm endpoints, reparametrizes
#     by 6D arc length, writes string_iter_XX.csv, and appends 04-string_stsm/convergence.csv.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us, after all 21 window em.gro files exist):
#   sbatch hpc/string_stsm_gpu.sbatch $(pwd) [N_ITERS=12] [M_SWARMS=10] [K_RELAX=800.0] [ALPHA=0.5]

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/string_stsm_gpu.sbatch <run_dir> [N_ITERS] [M_SWARMS] [K_RELAX] [ALPHA]}"
N_ITERS="${2:-12}"
M_SWARMS="${3:-10}"
K_RELAX="${4:-800.0}"
ALPHA="${5:-0.5}"

RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"
source "${RUN_DIR}/hpc/gmx_env.sh"

WIN_ROOT="${RUN_DIR}/03-manual_us/windows"
STSM_ROOT="${RUN_DIR}/04-string_stsm"
STSM_PY="${RUN_DIR}/scripts/string_stsm.py"
RELAX_TMPL="${RUN_DIR}/mdp/string_relax.mdp"
SWARM_MDP="${RUN_DIR}/mdp/string_swarm.mdp"
CONV_CSV="${STSM_ROOT}/convergence.csv"

for req in "${STSM_PY}" "${RELAX_TMPL}" "${SWARM_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${STSM_ROOT}" "${RUN_DIR}/logs"

for i in $(seq 1 21); do
    win_id=$(printf "w%02d" "${i}")
    for req in "${WIN_ROOT}/${win_id}/em.gro" "${WIN_ROOT}/${win_id}/topol.top" "${WIN_ROOT}/${win_id}/index_multicv.ndx"; do
        if [[ ! -f "${req}" ]]; then
            echo "Missing Stage 1 prep output for ${win_id}: ${req}" >&2
            exit 1
        fi
    done
done

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  N_ITERS=${N_ITERS}  M_SWARMS=${M_SWARMS}  K_RELAX=${K_RELAX}  ALPHA=${ALPHA}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

INIT_CSV="${STSM_ROOT}/string_iter_00.csv"
if [[ ! -f "${INIT_CSV}" ]]; then
    python3 "${STSM_PY}" init \
        --windows_dir "${WIN_ROOT}" \
        --gro_name em.gro \
        --n_windows 21 \
        --out_csv "${INIT_CSV}"
fi

for it in $(seq 1 "${N_ITERS}"); do
    prev_it=$((it - 1))
    prev_csv="${STSM_ROOT}/$(printf "string_iter_%02d.csv" "${prev_it}")"
    next_csv="${STSM_ROOT}/$(printf "string_iter_%02d.csv" "${it}")"
    iter_dir="${STSM_ROOT}/$(printf "iter_%02d" "${it}")"
    prev_dir="${STSM_ROOT}/$(printf "iter_%02d" "${prev_it}")"

    if [[ -f "${next_csv}" ]]; then
        echo "=== Skipping completed iteration ${it} (${next_csv} exists) ==="
        continue
    fi

    echo "=== Starting STSM iteration ${it}/${N_ITERS} at $(date) ==="
    mkdir -p "${iter_dir}"

    for i in $(seq 2 20); do
        win_id=$(printf "w%02d" "${i}")
        wdir="${iter_dir}/${win_id}"
        mkdir -p "${wdir}"
        topol="${WIN_ROOT}/${win_id}/topol.top"
        ndx="${WIN_ROOT}/${win_id}/index_multicv.ndx"

        if [[ "${it}" -eq 1 ]]; then
            start_gro="${WIN_ROOT}/${win_id}/em.gro"
        else
            start_gro="${prev_dir}/${win_id}/relax.gro"
        fi

        cd "${wdir}"

        # 1. Relax image onto current string center (100 ps NPT, 6D harmonic restraint)
        if [[ ! -f relax.gro ]]; then
            python3 "${STSM_PY}" stamp \
                --template "${RELAX_TMPL}" \
                --string_csv "${prev_csv}" \
                --win_id "${win_id}" \
                --k_relax "${K_RELAX}" \
                --out_mdp relax.mdp
            run_gmx grompp \
                -f relax.mdp \
                -c "${start_gro}" \
                -p "${topol}" \
                -n "${ndx}" \
                -o relax.tpr \
                -maxwarn 2
            run_gmx mdrun -deffnm relax \
                -px relax_pullx.xvg -pf relax_pullf.xvg \
                -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
                -nb gpu -pme gpu -bonded gpu
        fi

        # 2. Launch M_SWARMS unbiased 20 ps NPT trajectories from relax.gro
        for m in $(seq 1 "${M_SWARMS}"); do
            sw=$(printf "swarm_%02d" "${m}")
            if [[ -f "${sw}.done" && -s "${sw}_pullx.xvg" ]]; then
                continue
            fi
            run_gmx grompp \
                -f "${SWARM_MDP}" \
                -c relax.gro \
                -p "${topol}" \
                -n "${ndx}" \
                -o "${sw}.tpr" \
                -maxwarn 2
            run_gmx mdrun -deffnm "${sw}" \
                -px "${sw}_pullx.xvg" \
                -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
                -nb gpu -pme gpu -bonded gpu
            test -f "${sw}.gro" && test -s "${sw}_pullx.xvg" && touch "${sw}.done"
            # Remove bulky per-swarm binaries immediately to keep /tgen_labs lean
            rm -f "${sw}.tpr" "${sw}.trr" "${sw}.cpt" "${sw}.gro" "${sw}.edr" "${sw}.log"
        done
    done

    # Average swarm endpoints and reparametrize string evenly in 6D arc length
    python3 "${STSM_PY}" update \
        --prev_csv "${prev_csv}" \
        --iter_dir "${iter_dir}" \
        --iter_idx "${it}" \
        --m_swarms "${M_SWARMS}" \
        --alpha "${ALPHA}" \
        --out_csv "${next_csv}" \
        --conv_csv "${CONV_CSV}"
done

echo "=== STSM finished ${N_ITERS} iterations at $(date) ==="
cat "${CONV_CSV}"
