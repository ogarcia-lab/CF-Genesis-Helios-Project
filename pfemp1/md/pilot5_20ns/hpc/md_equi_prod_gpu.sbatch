#!/usr/bin/env bash
#SBATCH -J md_c5_gpu
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 6:00:00
#SBATCH --array=1-4%4
#SBATCH --no-requeue
#SBATCH -o logs/md_gpu_%A_%a.out
#SBATCH -e logs/md_gpu_%A_%a.err

# Stage 2 (GPU): Run 200 ps restrained NPT equilibration (printing ns/day benchmark) followed
# by 20 ns unrestrained NPT production and PBC-centered protein PDB export for all 4 PepSeq systems.
#
# Usage (from pfemp1/md/pilot5_20ns, after md_prep_cpu.sbatch completes):
#   sbatch hpc/md_equi_prod_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/md_equi_prod_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/systems_pepseq4.csv"
EQUI_MDP="${RUN_DIR}/mdp/equi.mdp"
PROD_MDP="${RUN_DIR}/mdp/prod_20ns.mdp"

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

mkdir -p "${EQUI_DIR}" "${MD_DIR}"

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

# Build an index group on the unique Chain A EB/EBS pocket (residues 181-211 = HB3 648-678)
# so trjconv centers cleanly on the pocket without splitting Chain A and Chain B across PBC.
printf "r 181-211\nq\n" | run_gmx make_ndx -f prod.tpr -o index_pbc.ndx
printf "r_181-211\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -o prod_protein_pbc.xtc
printf "r_181-211\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o prod_protein_201f.pdb
printf "Protein\n" | run_gmx convert-tpr -s prod.tpr -o prod_protein.tpr

date
echo "Stage 2 MD + trajectory export complete for ${SYS_ID}"
