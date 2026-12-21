#!/usr/bin/env bash
#SBATCH -J apo_msmd
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 6:00:00
#SBATCH --array=1-2
#SBATCH --no-requeue
#SBATCH -o logs/smd_multi_%A_%a.out
#SBATCH -e logs/smd_multi_%A_%a.err

# Bidirectional 6-coordinate steered NPT MD (10 ns) + unrestrained relaxation check (5 ns):
#   task 1: fwd_open_to_closed (starts from apo_open 50 ns endpoint + topology)
#   task 2: rev_closed_to_open (starts from apo_closed 50 ns endpoint + topology)
# Writes under 01c-smd_multi/ so earlier Stage 1/2 directories remain untouched.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us):
#   sbatch hpc/us_smd_multi_bidir_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/us_smd_multi_bidir_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

case "${SLURM_ARRAY_TASK_ID}" in
    1)
        MODE="fwd_open_to_closed"
        SRC_SYS="hb3var03_1_719__apo_open"
        SMD_MDP="${RUN_DIR}/mdp/smd_multi_fwd_open_to_closed.mdp"
        ;;
    2)
        MODE="rev_closed_to_open"
        SRC_SYS="hb3var03_1_719__apo_closed"
        SMD_MDP="${RUN_DIR}/mdp/smd_multi_rev_closed_to_open.mdp"
        ;;
    *)
        echo "Unexpected SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID} (expected 1 or 2)" >&2
        exit 1
        ;;
esac

SRC_DIR="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '../../apo_hb3var03_1_719/${SRC_SYS}')))")"
SRC_TOP="${SRC_DIR}/00-prep/topol.top"
SRC_POSRE="${SRC_DIR}/00-prep/posre.itp"
SRC_GRO="${SRC_DIR}/02-MD/prod.gro"
RELAX_MDP="${RUN_DIR}/mdp/relax_multi_5ns.mdp"
BUILD_NDX_PY="${RUN_DIR}/scripts/build_multicv_index.py"

for req in "${SRC_TOP}" "${SRC_GRO}" "${SMD_MDP}" "${RELAX_MDP}" "${BUILD_NDX_PY}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

OUT_DIR="${RUN_DIR}/01c-smd_multi/${MODE}"
mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"
cp "${SRC_TOP}" "${OUT_DIR}/topol.top"
if [[ -f "${SRC_POSRE}" ]]; then
    cp "${SRC_POSRE}" "${OUT_DIR}/posre.itp"
fi
cp "${SRC_GRO}" "${OUT_DIR}/start_50ns.gro"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${SLURM_ARRAY_TASK_ID}  MODE=${MODE}  SRC_SYS=${SRC_SYS}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

cd "${OUT_DIR}"
printf "q\n" | run_gmx make_ndx -f start_50ns.gro -o index_multicv.ndx
python3 "${BUILD_NDX_PY}" \
    --gro start_50ns.gro \
    --in_ndx index_multicv.ndx \
    --out_ndx index_multicv.ndx

# Stage A: 10 ns multi-coordinate steered MD
if [[ ! -f smd.tpr ]]; then
    run_gmx grompp \
        -f "${SMD_MDP}" \
        -c start_50ns.gro \
        -p topol.top \
        -n index_multicv.ndx \
        -o smd.tpr \
        -maxwarn 2
fi
if [[ ! -f smd.gro ]]; then
    run_gmx mdrun -v -deffnm smd -cpi smd.cpt \
        -px smd_pullx.xvg -pf smd_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Multi-CV SMD throughput (${MODE}) ==="
grep -E "Performance:" "${OUT_DIR}/smd.log" || true

if [[ ! -f smd_protein_101f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f smd.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv -s smd.tpr -f smd.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o smd_protein_101f.pdb
fi

# Stage B: 5 ns unrestrained relaxation from the 10 ns SMD endpoint
if [[ ! -f relax.tpr ]]; then
    run_gmx grompp \
        -f "${RELAX_MDP}" \
        -c smd.gro \
        -p topol.top \
        -n index_multicv.ndx \
        -o relax.tpr \
        -maxwarn 2
fi
if [[ ! -f relax.gro ]]; then
    run_gmx mdrun -v -deffnm relax -cpi relax.cpt \
        -px relax_pullx.xvg -pf relax_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Post-SMD 5 ns unrestrained relaxation throughput (${MODE}) ==="
grep -E "Performance:" "${OUT_DIR}/relax.log" || true

if [[ ! -f relax_protein_51f.pdb ]]; then
    if [[ ! -f index_pbc.ndx ]]; then
        printf "r 648-678\nq\n" | run_gmx make_ndx -f relax.tpr -o index_pbc.ndx
    fi
    printf "r_648-678\nProtein\n" | run_gmx trjconv -s relax.tpr -f relax.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 5 -o relax_protein_51f.pdb
fi

date
echo "Multi-CV bidirectional SMD + 5 ns relaxation (${MODE}) complete."
