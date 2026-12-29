#!/usr/bin/env bash
#SBATCH -J rbfe_ext10
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH -t 12:00:00
#SBATCH --array=1-3%3
#SBATCH --no-requeue
#SBATCH -o logs/rbfe_ext10_%A_%a.out
#SBATCH -e logs/rbfe_ext10_%A_%a.err

# Extend an existing completed 18-window (5 ns/window) Round 2 leg to 10 ns/window in place
# using non-destructive backups (prod_5ns.tpr, dhdl_5ns.xvg), splitting 18 windows across
# 3 concurrent A100 tasks:
#   Task 1 -> lam00..lam05
#   Task 2 -> lam06..lam11
#   Task 3 -> lam12..lam17
# (~7.5 hr per task at ~97 ns/day, well inside the 12 hr limit.)
#
# When all 18 windows complete (prod_10ns.done), the last finishing task claims an atomic
# lock directory and runs `gmx bar` at -b 1000, -b 3000, and -b 5000 plus exports 41-frame
# PBC-centered trajectories for lam00, lam06, lam07, and lam17.
#
# Usage (from pfemp1/md/FEP/single_site_rbfe):
#   sbatch hpc/rbfe_r2_extend10ns_gpu.sbatch $(pwd) N97L complex

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/rbfe_r2_extend10ns_gpu.sbatch <run_dir> [MUT_ID=N97L] [LEG=complex]}"
MUT_ID="${2:-N97L}"
LEG="${3:-complex}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

LEG_DIR="${RUN_DIR}/runs_r2/${MUT_ID}/${LEG}"
PREP_DIR="${LEG_DIR}/00-prep"
export SINGULARITYENV_GMXLIB="${PREP_DIR}:/opt/gromacs/2026.3/share/gromacs/top"
OMP="${SLURM_CPUS_PER_TASK:-8}"

case "${SLURM_ARRAY_TASK_ID}" in
    1) W_START=0;  W_END=5  ;;
    2) W_START=6;  W_END=11 ;;
    3) W_START=12; W_END=17 ;;
    *) echo "Unexpected SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} (expected 1..3)" >&2; exit 1 ;;
esac

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  MUT=${MUT_ID}  LEG=${LEG}  WINDOWS=${W_START}..${W_END}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

for IDX in $(seq "${W_START}" "${W_END}"); do
    printf -v LAM_TAG "lam%02d" "${IDX}"
    WDIR="${LEG_DIR}/${LAM_TAG}"
    if [[ -f "${WDIR}/prod_10ns.done" ]]; then
        echo "[SKIP] ${MUT_ID}/${LEG}/${LAM_TAG} already extended to 10 ns."
        continue
    fi
    for req in "${WDIR}/prod.tpr" "${WDIR}/prod.cpt" "${WDIR}/dhdl.xvg"; do
        if [[ ! -f "${req}" ]]; then
            echo "ERROR: Missing ${req} for extension." >&2
            exit 1
        fi
    done

    echo "=== Extending ${MUT_ID}/${LEG}/${LAM_TAG} from 5 ns to 10 ns ==="
    date
    cd "${WDIR}"
    cp -n prod.tpr prod_5ns.tpr
    cp -n dhdl.xvg dhdl_5ns.xvg

    run_gmx convert-tpr -s prod_5ns.tpr -until 10000 -o prod.tpr
    run_gmx mdrun -deffnm prod -cpi prod.cpt -dhdl dhdl.xvg -append \
        -ntmpi 1 -ntomp "${OMP}" -pin on -nb gpu -pme gpu -bonded gpu

    python3 - "${WDIR}/dhdl.xvg" <<'PY'
import sys
last_t = -1.0
with open(sys.argv[1]) as fh:
    for line in fh:
        if not line or line[0] in ("#", "@"):
            continue
        parts = line.split()
        if parts:
            last_t = float(parts[0])
print(f"Verified last dhdl timestamp: {last_t:.1f} ps")
if last_t < 9999.0:
    raise SystemExit(f"ERROR: Expected >= 9999.0 ps in {sys.argv[1]}, got {last_t:.1f}")
PY
    touch "${WDIR}/prod_10ns.done"
done

# If all 18 windows finished 10 ns, let exactly one task run BAR and export diagnostic PDBs
DONE_COUNT="$(find "${LEG_DIR}" -maxdepth 2 -name "prod_10ns.done" | wc -l | tr -d ' ')"
echo "Completed 10 ns windows across ${MUT_ID}/${LEG}: ${DONE_COUNT}/18"

if [[ "${DONE_COUNT}" -eq 18 ]]; then
    if mkdir "${LEG_DIR}/.bar_10ns.lock" 2>/dev/null; then
        cd "${LEG_DIR}"
        for B_PS in 1000 3000 5000; do
            echo "=== Running gmx bar -b ${B_PS} (10 ns dataset) ==="
            run_gmx bar -f lam*/dhdl.xvg \
                -o "bar_dg_10ns_b${B_PS}.xvg" \
                -oi "barint_10ns_b${B_PS}.xvg" \
                -oh "barhist_10ns_b${B_PS}.xvg" \
                -b "${B_PS}" | tee "bar_summary_10ns_b${B_PS}.txt"
        done

        for PAIR in "lam00:wt_lam00_10ns_41f.pdb" "lam06:lam06_10ns_41f.pdb" "lam07:lam07_10ns_41f.pdb" "lam17:mut_lam17_10ns_41f.pdb"; do
            LAM="${PAIR%%:*}"
            OUT_PDB="${PAIR##*:}"
            if [[ -f "${LAM}/prod.xtc" ]] && [[ -f "${LAM}/prod.tpr" ]]; then
                if [[ "${LEG}" == "complex" ]]; then
                    printf "ri 648-678\nname 20 EB_EBS\nq\n" | run_gmx make_ndx -f "${LAM}/prod.gro" -o "${LAM}/index_eb.ndx" >/dev/null 2>&1 || true
                    if grep -q "EB_EBS" "${LAM}/index_eb.ndx" 2>/dev/null; then
                        printf "EB_EBS\nProtein\n" | run_gmx trjconv \
                            -s "${LAM}/prod.tpr" -f "${LAM}/prod.xtc" -n "${LAM}/index_eb.ndx" \
                            -o "${OUT_PDB}" -pbc mol -center -ur compact -skip 5
                    else
                        printf "Protein\nProtein\n" | run_gmx trjconv \
                            -s "${LAM}/prod.tpr" -f "${LAM}/prod.xtc" \
                            -o "${OUT_PDB}" -pbc mol -center -ur compact -skip 5
                    fi
                else
                    printf "Protein\nProtein\n" | run_gmx trjconv \
                        -s "${LAM}/prod.tpr" -f "${LAM}/prod.xtc" \
                        -o "${OUT_PDB}" -pbc mol -center -ur compact -skip 5
                fi
            fi
        done
    else
        echo "Another array task already claimed 10 ns BAR/export lock; skipping."
    fi
fi

date
echo "10 ns extension task ${SLURM_ARRAY_TASK_ID} complete for ${MUT_ID}/${LEG}."
