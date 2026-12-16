#!/usr/bin/env bash
#SBATCH -J md_nat5_gpu
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 16:00:00
#SBATCH --no-requeue
#SBATCH -o logs/md_nat5_gpu_%j.out
#SBATCH -e logs/md_nat5_gpu_%j.err

# System 5 (GPU): Run 200 ps restrained NPT equilibration followed by 20 ns unrestrained NPT
# production and PBC-centered protein PDB export for DP4_15715__hb3var03_native_1_719 (822 aa complex).
#
# Usage (from pfemp1/md/pilot5_20ns, after md_native5_cpu.sbatch completes):
#   sbatch hpc/md_native5_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/md_native5_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

SYS_ID="DP4_15715__hb3var03_native_1_719"
SYS_DIR="${RUN_DIR}/${SYS_ID}"
PREP_DIR="${SYS_DIR}/00-prep"
EM_GRO="${SYS_DIR}/01-em+equi/em/em.gro"
EQUI_DIR="${SYS_DIR}/01-em+equi/equi"
MD_DIR="${SYS_DIR}/02-MD"
EQUI_MDP="${RUN_DIR}/mdp/equi.mdp"
PROD_MDP="${RUN_DIR}/mdp/prod_20ns.mdp"

for req in "${PREP_DIR}/topol.top" "${EM_GRO}" "${EQUI_MDP}" "${PROD_MDP}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file for ${SYS_ID}: ${req}" >&2
        exit 1
    fi
done

mkdir -p "${EQUI_DIR}" "${MD_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  SYS_ID=${SYS_ID}"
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

# Center on the unique Chain A EB/EBS pocket (HB3VAR03 residues 648-678; Chain B is 1-103).
printf "r 648-678\nq\n" | run_gmx make_ndx -f prod.tpr -o index_pbc.ndx
printf "r_648-678\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -o prod_protein_pbc.xtc
printf "r_648-678\nProtein\n" | run_gmx trjconv -s prod.tpr -f prod.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o prod_protein_201f.pdb
printf "Protein\n" | run_gmx convert-tpr -s prod.tpr -o prod_protein.tpr

date
echo "System 5 MD + trajectory export complete."
