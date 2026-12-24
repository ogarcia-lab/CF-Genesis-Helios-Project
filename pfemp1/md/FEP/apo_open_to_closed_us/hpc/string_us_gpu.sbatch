#!/usr/bin/env bash
#SBATCH -J apo_str_us
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --array=1-21%4
#SBATCH --no-requeue
#SBATCH -o logs/str_us_%A_%a.out
#SBATCH -e logs/str_us_%A_%a.err

# Follow-up 21-window 6D umbrella sampling along the converged STSM minimum free energy path
# (default: 04-string_stsm/string_iter_16.csv, k = 1000 kJ/mol/nm^2, 10 ns per window, no EBS restraints).
# Throttled to 4 concurrent A100 GPUs (~2 hr/window -> ~10-11 hr total walltime).
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us):
#   sbatch hpc/string_us_gpu.sbatch $(pwd) [STRING_CSV] [K_US=1000.0] [ITER_TAG=iter_16]

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/string_us_gpu.sbatch <run_dir> [STRING_CSV] [K_US] [ITER_TAG]}"
STRING_CSV_ARG="${2:-04-string_stsm/string_iter_16.csv}"
K_US="${3:-1000.0}"
ITER_TAG="${4:-iter_16}"

RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"
STRING_CSV="$(python3 -c "import os; p='${STRING_CSV_ARG}'; print(os.path.abspath(p if os.path.isabs(p) else os.path.join('${RUN_DIR}', p)))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

STSM_PY="${RUN_DIR}/scripts/string_stsm.py"
TMPL_MDP="${RUN_DIR}/mdp/string_us_10ns.mdp"
WIN_ID="$(printf "w%02d" "${SLURM_ARRAY_TASK_ID}")"
BASE_WIN="${RUN_DIR}/03-manual_us/windows/${WIN_ID}"
OUT_DIR="${RUN_DIR}/05-string_us/windows/${WIN_ID}"

for req in "${STRING_CSV}" "${STSM_PY}" "${TMPL_MDP}" "${BASE_WIN}/topol.top" "${BASE_WIN}/index_multicv.ndx"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

if [[ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]] || [[ "${SLURM_ARRAY_TASK_ID}" -eq 21 ]]; then
    START_GRO="${BASE_WIN}/equi.gro"
else
    START_GRO="${RUN_DIR}/04-string_stsm/${ITER_TAG}/${WIN_ID}/relax.gro"
fi

if [[ ! -f "${START_GRO}" ]]; then
    echo "Missing starting coordinate file for ${WIN_ID}: ${START_GRO}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}" "${RUN_DIR}/logs"
cd "${OUT_DIR}"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${SLURM_ARRAY_TASK_ID}  WIN_ID=${WIN_ID}"
echo "STRING_CSV=${STRING_CSV}  K_US=${K_US}  START_GRO=${START_GRO}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

if [[ ! -f us.tpr ]]; then
    python3 "${STSM_PY}" stamp \
        --template "${TMPL_MDP}" \
        --string_csv "${STRING_CSV}" \
        --win_id "${WIN_ID}" \
        --k_relax "${K_US}" \
        --out_mdp us.mdp
    run_gmx grompp \
        -f us.mdp \
        -c "${START_GRO}" \
        -p "${BASE_WIN}/topol.top" \
        -n "${BASE_WIN}/index_multicv.ndx" \
        -o us.tpr \
        -maxwarn 2
fi

if [[ ! -f us.gro ]]; then
    run_gmx mdrun -v -deffnm us -cpi us.cpt \
        -px us_pullx.xvg -pf us_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== 6D String US throughput (${WIN_ID}) ==="
grep -E "Performance:" "${OUT_DIR}/us.log" || true

# Export PBC-centered 51-frame protein trajectory for visual and EBS helix checks
if [[ ! -f us_protein_51f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f us.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv \
        -s us.tpr -f us.xtc -n index_pbc.ndx \
        -pbc mol -center -ur compact -skip 10 -o us_protein_51f.pdb
fi

date
echo "6D String US complete for ${WIN_ID}."
