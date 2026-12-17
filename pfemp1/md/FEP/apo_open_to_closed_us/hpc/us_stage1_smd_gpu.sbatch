#!/usr/bin/env bash
#SBATCH -J apo_us_smd
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --no-requeue
#SBATCH -o logs/us_smd_%j.out
#SBATCH -e logs/us_smd_%j.err

# Stage 1 (GPU): Run 10 ns steered NPT MD from equilibrated apo_open (HB3VAR03 1-719) toward
# the closed state along xi_epi = d1 - d2 (plus gentle d3 wall guide), select 20 window seed
# frames, and extract init.gro + us.mdp for Stage 2 umbrella sampling.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us):
#   mkdir -p logs
#   sbatch hpc/us_stage1_smd_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/us_stage1_smd_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

APO_OPEN_DIR="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '../../apo_hb3var03_1_719/hb3var03_1_719__apo_open')))")"
SRC_TOP="${APO_OPEN_DIR}/00-prep/topol.top"
SRC_POSRE="${APO_OPEN_DIR}/00-prep/posre.itp"
SRC_EQUI_GRO="${APO_OPEN_DIR}/01-em+equi/equi/equi.gro"
SRC_EQUI_CPT="${APO_OPEN_DIR}/01-em+equi/equi/equi.cpt"

MANIFEST="${RUN_DIR}/inputs/windows_20.csv"
SMD_MDP="${RUN_DIR}/mdp/smd_open_to_closed.mdp"
US_MDP_TMPL="${RUN_DIR}/mdp/us_window_template.mdp"
BUILD_NDX_PY="${RUN_DIR}/scripts/build_cv_index.py"
EXTRACT_PY="${RUN_DIR}/scripts/extract_us_windows.py"

for req in "${SRC_TOP}" "${SRC_EQUI_GRO}" "${SRC_EQUI_CPT}" "${MANIFEST}" "${SMD_MDP}" "${US_MDP_TMPL}" "${BUILD_NDX_PY}" "${EXTRACT_PY}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

PREP_DIR="${RUN_DIR}/00-prep"
SMD_DIR="${RUN_DIR}/01-smd"
WIN_ROOT="${RUN_DIR}/02-windows"
mkdir -p "${PREP_DIR}" "${SMD_DIR}" "${WIN_ROOT}" "${RUN_DIR}/logs"

cp "${SRC_TOP}" "${PREP_DIR}/topol.top"
if [[ -f "${SRC_POSRE}" ]]; then
    cp "${SRC_POSRE}" "${PREP_DIR}/posre.itp"
fi
cp "${SRC_EQUI_GRO}" "${PREP_DIR}/start_open_equi.gro"
cp "${SRC_EQUI_CPT}" "${PREP_DIR}/start_open_equi.cpt"

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  RUN_DIR=${RUN_DIR}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

printf "q\n" | run_gmx make_ndx -f "${PREP_DIR}/start_open_equi.gro" -o "${PREP_DIR}/index_cv.ndx"
python3 "${BUILD_NDX_PY}" \
    --gro "${PREP_DIR}/start_open_equi.gro" \
    --in_ndx "${PREP_DIR}/index_cv.ndx" \
    --out_ndx "${PREP_DIR}/index_cv.ndx"

cd "${SMD_DIR}"
if [[ ! -f smd.tpr ]]; then
    run_gmx grompp \
        -f "${SMD_MDP}" \
        -c "${PREP_DIR}/start_open_equi.gro" \
        -t "${PREP_DIR}/start_open_equi.cpt" \
        -p "${PREP_DIR}/topol.top" \
        -n "${PREP_DIR}/index_cv.ndx" \
        -o smd.tpr \
        -maxwarn 1
fi
if [[ ! -f smd.gro ]]; then
    run_gmx mdrun -v -deffnm smd -cpi smd.cpt \
        -px smd_pullx.xvg -pf smd_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Steered MD throughput ==="
grep -E "Performance:" "${SMD_DIR}/smd.log" || true

python3 "${EXTRACT_PY}" \
    --pullx "${SMD_DIR}/smd_pullx.xvg" \
    --windows_csv "${MANIFEST}" \
    --mdp_template "${US_MDP_TMPL}" \
    --windows_dir "${WIN_ROOT}" \
    --seed_csv "${SMD_DIR}/window_seed_times.csv" \
    --snap_ps 10.0

while IFS=, read -r wid _ _ t_ps _ _ _; do
    if [[ "${wid}" == "win_id" ]]; then
        continue
    fi
    wdir="${WIN_ROOT}/${wid}"
    if [[ ! -f "${wdir}/init.gro" ]]; then
        printf "System\n" | run_gmx trjconv \
            -s "${SMD_DIR}/smd.tpr" \
            -f "${SMD_DIR}/smd.xtc" \
            -dump "${t_ps}" \
            -o "${wdir}/init.gro"
    fi
done < "${SMD_DIR}/window_seed_times.csv"

# Export PBC-centered 101-frame protein trajectory for visual VMD check before Stage 2
cd "${SMD_DIR}"
printf "r 648-678\nq\n" | run_gmx make_ndx -f smd.tpr -o index_pbc.ndx
printf "r_648-678\nProtein\n" | run_gmx trjconv -s smd.tpr -f smd.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o smd_protein_101f.pdb

date
echo "Stage 1 SMD + 20 umbrella window seed extraction complete."
