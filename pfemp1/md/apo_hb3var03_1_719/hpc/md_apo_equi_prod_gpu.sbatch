#!/usr/bin/env bash
#SBATCH -J md_apo_gpu
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 16:00:00
#SBATCH --array=1-2%2
#SBATCH --no-requeue
#SBATCH -o logs/md_apo_gpu_%A_%a.out
#SBATCH -e logs/md_apo_gpu_%A_%a.err

# Stage 2 (GPU): Run 200 ps restrained NPT equilibration followed by 50 ns unrestrained NPT
# production and PBC-centered trajectory export for both apo HB3VAR03 (1-719) endpoints.
#
# Usage (from pfemp1/md/apo_hb3var03_1_719, after md_apo_prep_cpu.sbatch completes):
#   sbatch hpc/md_apo_equi_prod_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/md_apo_equi_prod_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/systems_apo2.csv"
EQUI_MDP="${RUN_DIR}/mdp/equi.mdp"
PROD_MDP="${RUN_DIR}/mdp/prod_50ns.mdp"

for req in "${MANIFEST}" "${EQUI_MDP}" "${PROD_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

TASK_ID="${SLURM_ARRAY_TASK_ID}"
SYS_ID="$(python3 - "${MANIFEST}" "${TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
print(rows[idx]["sys_id"])
PY
)"

SYS_DIR="${RUN_DIR}/${SYS_ID}"
PREP_DIR="${SYS_DIR}/00-prep"
EM_GRO="${SYS_DIR}/01-em+equi/em/em.gro"
EQUI_DIR="${SYS_DIR}/01-em+equi/equi"
MD_DIR="${SYS_DIR}/02-MD"

for req in "${PREP_DIR}/topol.top" "${EM_GRO}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing Stage 1 prep output for ${SYS_ID}: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${EQUI_DIR}" "${MD_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${TASK_ID}  SYS_ID=${SYS_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

cd "${EQUI_DIR}"
if [[ ! -f equi.gro ]]; then
    run_gmx grompp -f "${EQUI_MDP}" -c "${EM_GRO}" -r "${EM_GRO}" -p "${PREP_DIR}/topol.top" -o equi.tpr -maxwarn 1
    run_gmx mdrun -v -deffnm equi -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on -nb gpu -pme gpu -bonded gpu
fi

echo "=== Equilibration throughput (${SYS_ID}) ==="
grep -E "Performance:" "${EQUI_DIR}/equi.log" || true

cd "${MD_DIR}"
if [[ ! -f prod.tpr ]]; then
    run_gmx grompp -f "${PROD_MDP}" -c "${EQUI_DIR}/equi.gro" -t "${EQUI_DIR}/equi.cpt" -p "${PREP_DIR}/topol.top" -o prod.tpr -maxwarn 1
fi
if [[ ! -f prod.gro ]]; then
    run_gmx mdrun -v -deffnm prod -cpi prod.cpt -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on -nb gpu -pme gpu -bonded gpu
fi

echo "=== Production throughput (${SYS_ID}) ==="
grep -E "Performance:" "${MD_DIR}/prod.log" || true

# Center on the HB3VAR03 648-678 EB/EBS motif so the entire 719-aa protein stays whole across PBC.
printf "r 648-678\nq\n" | run_gmx make_ndx -f prod.tpr -o index_pbc.ndx
printf "r_648-678\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -o prod_protein_pbc.xtc
printf "r_648-678\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o prod_protein_251f.pdb
printf "Protein\n" | run_gmx convert-tpr -s prod.tpr -o prod_protein.tpr

date
echo "Stage 2 apo MD + trajectory export complete for ${SYS_ID}"
