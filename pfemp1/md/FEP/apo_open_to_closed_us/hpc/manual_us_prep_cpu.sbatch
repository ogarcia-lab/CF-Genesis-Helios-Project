#!/usr/bin/env bash
#SBATCH -J apo_mus_prep
#SBATCH -p compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH -t 2:00:00
#SBATCH --array=1-21%7
#SBATCH --no-requeue
#SBATCH -o logs/mus_prep_%A_%a.out
#SBATCH -e logs/mus_prep_%A_%a.err

# Stage 1 (CPU): Build each manual-seeded apo HB3VAR03 1-719 umbrella window race-free
# from apo_open/apo_closed frame 125 (25 ns), run pdb2gmx (AMBER99SB-ILDN/TIP3P), verify
# all 16 canonical disulfides, solvate with 150 mM NaCl, energy minimize, build the 7
# multi-CV CA index groups, and stamp us.mdp for Stage 2 GPU equilibration + sampling.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us):
#   mkdir -p logs
#   sbatch hpc/manual_us_prep_cpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/manual_us_prep_cpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/manual_windows_21.csv"
EM_MDP="${RUN_DIR}/mdp/manual_us_em.mdp"
TMPL_MDP="${RUN_DIR}/mdp/manual_us_window_template.mdp"
BUILD_SEEDS_PY="${RUN_DIR}/scripts/build_manual_seeds.py"
BUILD_NDX_PY="${RUN_DIR}/scripts/build_multicv_index.py"

APO_ROOT="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '../../apo_hb3var03_1_719')))")"
OPEN_TRAJ="${APO_ROOT}/hb3var03_1_719__apo_open/02-MD/prod_protein_251f.pdb"
CLOSED_TRAJ="${APO_ROOT}/hb3var03_1_719__apo_closed/02-MD/prod_protein_251f.pdb"
VERIFY_PY="${APO_ROOT}/scripts/prep_apo_pdb.py"

for req in "${MANIFEST}" "${EM_MDP}" "${TMPL_MDP}" "${BUILD_SEEDS_PY}" "${BUILD_NDX_PY}" "${OPEN_TRAJ}" "${CLOSED_TRAJ}" "${VERIFY_PY}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

read -r WIN_ID SEPI_TARGET K_FORCE < <(python3 - "${MANIFEST}" "${SLURM_ARRAY_TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
r = rows[idx]
print(r["win_id"], r["s_epi_target_nm"], r["k_kj_mol_nm2"])
PY
)

WIN_DIR="${RUN_DIR}/03-manual_us/windows/${WIN_ID}"
mkdir -p "${WIN_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  WIN_ID=${WIN_ID}  s_epi=${SEPI_TARGET}  k=${K_FORCE}"
date

cd "${WIN_DIR}"

if [[ ! -f "${WIN_ID}.pdb" ]]; then
    python3 "${BUILD_SEEDS_PY}" \
        --open_pdb "${OPEN_TRAJ}" --open_frame 125 \
        --closed_pdb "${CLOSED_TRAJ}" --closed_frame 125 \
        --n_windows 21 \
        --only_window "${WIN_ID}" \
        --out_dir "${WIN_DIR}"
fi

if [[ ! -f topol.top || ! -f processed.gro ]]; then
    run_gmx pdb2gmx -f "${WIN_ID}.pdb" -o processed.gro -p topol.top -i posre.itp -ff amber99sb-ildn -water tip3p -ignh
fi

python3 "${VERIFY_PY}" verify_topol --top_dir "${WIN_DIR}"

if [[ ! -f em.gro ]]; then
    if [[ ! -f boxed.gro ]]; then
        run_gmx editconf -f processed.gro -o boxed.gro -c -d 1.2 -bt dodecahedron
    fi
    if [[ ! -f solv.gro ]]; then
        run_gmx solvate -cp boxed.gro -cs spc216.gro -o solv.gro -p topol.top
    fi
    if [[ ! -f solv_ions.gro ]]; then
        run_gmx grompp -f "${EM_MDP}" -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
        printf "SOL\n" | run_gmx genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15
    fi
    run_gmx grompp -f "${EM_MDP}" -c solv_ions.gro -p topol.top -o em.tpr -maxwarn 1
    run_gmx mdrun -v -deffnm em -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}"
fi

if [[ ! -f index_multicv.ndx ]] || ! grep -q "\[ HB_O_668 \]" index_multicv.ndx; then
    if [[ ! -f index_multicv.ndx ]]; then
        printf "q\n" | run_gmx make_ndx -f em.gro -o index_multicv.ndx
    fi
    python3 "${BUILD_NDX_PY}" --gro em.gro --in_ndx index_multicv.ndx --out_ndx index_multicv.ndx --with_ebs_hbonds
fi

python3 - "${TMPL_MDP}" us.mdp "${SEPI_TARGET}" "${K_FORCE}" <<'PY'
import sys
from pathlib import Path
tmpl = Path(sys.argv[1]).read_text()
sepi = sys.argv[3]
kval = sys.argv[4]
float(sepi)
float(kval)
out = tmpl.replace("__SEPI_TARGET__", sepi).replace("__K_FORCE__", kval)
if "__" in out:
    raise SystemExit("Unresolved template token remaining in us.mdp")
Path(sys.argv[2]).write_text(out)
PY

date
echo "Manual US Stage 1 prep complete for ${WIN_ID}."
