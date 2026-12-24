#!/usr/bin/env bash
#SBATCH -J rbfe_gpu
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH -t 20:00:00
#SBATCH --array=1-6%4
#SBATCH --no-requeue
#SBATCH -o logs/rbfe_gpu_%A_%a.out
#SBATCH -e logs/rbfe_gpu_%A_%a.err

# Stage 2 (GPU): Run 16 equilibrium lambda windows (EM + 100 ps restrained NPT + 5 ns NPT)
# for each mutation x leg in inputs/mutations.csv, run `gmx bar`, and export 21-frame
# PBC-centered endpoint trajectories (lam00 and lam15) for VMD inspection.
# Idempotent: skips any lambda window whose prod.gro and dhdl.xvg already exist.
#
# Usage (from pfemp1/md/FEP/single_site_rbfe):
#   sbatch --dependency=afterok:<PREP_JOBID> hpc/rbfe_windows_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/rbfe_windows_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/mutations.csv"
EM_TMPL="${RUN_DIR}/mdp/fep_em_template.mdp"
EQUI_TMPL="${RUN_DIR}/mdp/fep_equi_template.mdp"
PROD_TMPL="${RUN_DIR}/mdp/fep_prod_template.mdp"

for req in "${MANIFEST}" "${EM_TMPL}" "${EQUI_TMPL}" "${PROD_TMPL}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

TASK_LINE="$(python3 - "${MANIFEST}" "${SLURM_ARRAY_TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
r = rows[idx]
print(r["mut_id"], r["leg"])
PY
)"
read -r MUT_ID LEG <<< "${TASK_LINE}"

LEG_DIR="${RUN_DIR}/runs/${MUT_ID}/${LEG}"
PREP_DIR="${LEG_DIR}/00-prep"
TOP="${PREP_DIR}/topol_hyb.top"
EM0_GRO="${PREP_DIR}/em0.gro"

if [[ ! -f "${TOP}" ]] || [[ ! -f "${EM0_GRO}" ]]; then
    echo "Missing Stage 1 outputs for ${MUT_ID}/${LEG} in ${PREP_DIR}" >&2
    exit 1
fi

export SINGULARITYENV_GMXLIB="${PREP_DIR}:/opt/gromacs/2026.3/share/gromacs/top"
OMP="${SLURM_CPUS_PER_TASK:-8}"

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  MUT=${MUT_ID}  LEG=${LEG}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

for IDX in $(seq 0 15); do
    printf -v LAM_TAG "lam%02d" "${IDX}"
    WDIR="${LEG_DIR}/${LAM_TAG}"
    mkdir -p "${WDIR}"
    if [[ -f "${WDIR}/prod.gro" ]] && [[ -f "${WDIR}/dhdl.xvg" ]]; then
        echo "[SKIP] ${MUT_ID}/${LEG}/${LAM_TAG} already complete."
        continue
    fi

    echo "=== ${MUT_ID}/${LEG}/${LAM_TAG} (init-lambda-state=${IDX}) ==="
    date
    cd "${WDIR}"
    sed "s/__LAMBDA_IDX__/${IDX}/g" "${EM_TMPL}" > em.mdp
    sed "s/__LAMBDA_IDX__/${IDX}/g" "${EQUI_TMPL}" > equi.mdp
    sed "s/__LAMBDA_IDX__/${IDX}/g" "${PROD_TMPL}" > prod.mdp

    # Per-lambda steepest-descent EM (CPU)
    run_gmx grompp -f em.mdp -c "${EM0_GRO}" -r "${EM0_GRO}" -p "${TOP}" -o em.tpr -maxwarn 1
    run_gmx mdrun -deffnm em -ntmpi 1 -ntomp "${OMP}" -pin on

    # Per-lambda 100 ps restrained NPT equilibration (GPU nonbonded/PME/bonded, no -update gpu)
    run_gmx grompp -f equi.mdp -c em.gro -r em.gro -p "${TOP}" -o equi.tpr -maxwarn 1
    run_gmx mdrun -deffnm equi -ntmpi 1 -ntomp "${OMP}" -pin on -nb gpu -pme gpu -bonded gpu

    # Per-lambda 5 ns NPT production with calc-lambda-neighbors = -1 (no -update gpu)
    run_gmx grompp -f prod.mdp -c equi.gro -t equi.cpt -p "${TOP}" -o prod.tpr -maxwarn 1
    run_gmx mdrun -deffnm prod -dhdl dhdl.xvg -ntmpi 1 -ntomp "${OMP}" -pin on -nb gpu -pme gpu -bonded gpu

    if [[ ! -f "${WDIR}/prod.gro" ]] || [[ ! -f "${WDIR}/dhdl.xvg" ]]; then
        echo "ERROR: Production failed for ${MUT_ID}/${LEG}/${LAM_TAG}" >&2
        exit 1
    fi
done

cd "${LEG_DIR}"
echo "=== Running gmx bar (discarding first 1000 ps) ==="
run_gmx bar -f lam*/dhdl.xvg -o bar_dg.xvg -oi barint.xvg -oh barhist.xvg -b 1000 | tee bar_summary.txt

# Export 21-frame PBC-centered protein trajectories for endpoints (lam00 = WT, lam15 = mutant)
for PAIR in "lam00:wt_lam00_21f.pdb" "lam15:mut_lam15_21f.pdb"; do
    LAM="${PAIR%%:*}"
    OUT_PDB="${PAIR##*:}"
    if [[ -f "${LAM}/prod.xtc" ]] && [[ -f "${LAM}/prod.tpr" ]]; then
        if [[ "${LEG}" == "complex" ]]; then
            # Center on Chain A EB/EBS (HB3VAR03 648-678) so interface stays unbroken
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

date
echo "Stage 2 RBFE windows + BAR complete for ${MUT_ID}/${LEG}"
