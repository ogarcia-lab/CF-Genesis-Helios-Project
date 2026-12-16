#!/usr/bin/env bash
#SBATCH -J md_c5_prep
#SBATCH -p compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH -t 1:00:00
#SBATCH --array=1-4%4
#SBATCH --no-requeue
#SBATCH -o logs/md_prep_%A_%a.out
#SBATCH -e logs/md_prep_%A_%a.err

# Stage 1 (CPU): Convert AF3 mmCIFs to GROMACS-ready two-chain PDBs, build AMBER99SB-ILDN/TIP3P
# topologies (verifying exact 5 Chain A disulfides and 0 Chain B disulfides), solvate with 150 mM
# NaCl, and run steepest-descent energy minimization.
#
# Usage (from pfemp1/md/pilot5_20ns):
#   mkdir -p logs
#   sbatch hpc/md_prep_cpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/md_prep_cpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/systems_pepseq4.csv"
EM_MDP="${RUN_DIR}/mdp/em.mdp"
PREP_PY="${RUN_DIR}/scripts/prep_pdb_for_gmx.py"

for req in "${MANIFEST}" "${EM_MDP}" "${PREP_PY}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

TASK_ID="${SLURM_ARRAY_TASK_ID}"
SYS_LINE="$(python3 - "${MANIFEST}" "${TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
r = rows[idx]
print(r["sys_id"], r["af3_cif_rel"], r["disulfide_mode"])
PY
)"
read -r SYS_ID AF3_CIF_REL SS_MODE <<< "${SYS_LINE}"
CIF_PATH="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '${AF3_CIF_REL}')))")"

if [[ ! -f "${CIF_PATH}" ]]; then
    echo "Missing AF3 CIF for ${SYS_ID}: ${CIF_PATH}" >&2
    exit 1
fi

SYS_DIR="${RUN_DIR}/${SYS_ID}"
PREP_DIR="${SYS_DIR}/00-prep"
EM_DIR="${SYS_DIR}/01-em+equi/em"
mkdir -p "${PREP_DIR}" "${EM_DIR}"

echo "HOST=$(hostname)  TASK=${TASK_ID}  SYS_ID=${SYS_ID}  CIF=${CIF_PATH}"
date

python3 "${PREP_PY}" prep \
    --cif "${CIF_PATH}" \
    --out_pdb "${PREP_DIR}/complex_init.pdb" \
    --mode "${SS_MODE}"

cd "${PREP_DIR}"
rm -f topol.top topol_*.itp posre*.itp complex.gro box.gro solv.gro prep.gro tmp_ions.tpr \#*
run_gmx pdb2gmx \
    -f complex_init.pdb \
    -o complex.gro \
    -p topol.top \
    -i posre.itp \
    -ff amber99sb-ildn \
    -water tip3p \
    -ignh

python3 "${PREP_PY}" verify_topol --top_dir "${PREP_DIR}" --expected_chain_a_ss 5

run_gmx editconf -f complex.gro -o box.gro -c -d 1.2 -bt dodecahedron
run_gmx solvate -cp box.gro -cs spc216.gro -p topol.top -o solv.gro
run_gmx grompp -f "${EM_MDP}" -c solv.gro -p topol.top -o tmp_ions.tpr -maxwarn 1
printf "SOL\n" | run_gmx genion -s tmp_ions.tpr -p topol.top -o prep.gro -neutral -conc 0.15
rm -f tmp_ions.tpr \#*

cd "${EM_DIR}"
run_gmx grompp -f "${EM_MDP}" -c "${PREP_DIR}/prep.gro" -r "${PREP_DIR}/prep.gro" -p "${PREP_DIR}/topol.top" -o em.tpr
run_gmx mdrun -v -deffnm em -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on

if [[ ! -f "${EM_DIR}/em.gro" ]]; then
    echo "Energy minimization failed for ${SYS_ID}: missing em.gro" >&2
    exit 1
fi

date
echo "Stage 1 prep + EM complete for ${SYS_ID}"
