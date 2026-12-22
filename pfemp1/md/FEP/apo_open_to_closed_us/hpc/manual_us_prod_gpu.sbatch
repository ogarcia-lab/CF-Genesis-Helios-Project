#!/usr/bin/env bash
#SBATCH -J apo_mus_gpu
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 4:00:00
#SBATCH --array=1-21%4
#SBATCH --no-requeue
#SBATCH -o logs/mus_gpu_%A_%a.out
#SBATCH -e logs/mus_gpu_%A_%a.err

# Stage 2 (GPU): Run 200 ps heavy-atom-restrained NPT equilibration followed by 10 ns
# NPT umbrella sampling along s_epi = (d_ebsN_ch1 + d_eb_ebsN) - (d_turn_ch3 + d_eb_ebsC)
# for each manual-seeded window w01..w21. Throttled to 4 concurrent GPUs.
#
# Usage (from pfemp1/md/FEP/apo_open_to_closed_us, after manual_us_prep_cpu.sbatch finishes):
#   sbatch hpc/manual_us_prod_gpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/manual_us_prod_gpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

MANIFEST="${RUN_DIR}/inputs/manual_windows_21.csv"
TMPL_MDP="${RUN_DIR}/mdp/manual_us_window_template.mdp"
BUILD_NDX_PY="${RUN_DIR}/scripts/build_multicv_index.py"
APO_ROOT="$(python3 -c "import os; print(os.path.abspath(os.path.join('${RUN_DIR}', '../../apo_hb3var03_1_719')))")"
EQUI_MDP="${APO_ROOT}/mdp/equi.mdp"

for req in "${MANIFEST}" "${TMPL_MDP}" "${BUILD_NDX_PY}" "${EQUI_MDP}"; do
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
for req in "${WIN_DIR}/em.gro" "${WIN_DIR}/topol.top" "${WIN_DIR}/posre.itp" "${WIN_DIR}/index_multicv.ndx"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing Stage 1 output for ${WIN_ID}: ${req}" >&2
        exit 1
    fi
done

echo "HOST=$(hostname)  PARTITION=${SLURM_JOB_PARTITION:-?}  TASK=${SLURM_ARRAY_TASK_ID}  WIN_ID=${WIN_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
date

cd "${WIN_DIR}"

# Stage A: 200 ps heavy-atom-restrained NPT equilibration
if [[ ! -f equi.tpr ]]; then
    run_gmx grompp \
        -f "${EQUI_MDP}" \
        -c em.gro \
        -r em.gro \
        -p topol.top \
        -o equi.tpr \
        -maxwarn 1
fi
if [[ ! -f equi.gro ]]; then
    run_gmx mdrun -v -deffnm equi -cpi equi.cpt \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

# Stage B: 10 ns restrained umbrella window production
if [[ ! -f us.tpr ]]; then
    if ! grep -q "\[ HB_O_668 \]" index_multicv.ndx; then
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
    run_gmx grompp \
        -f us.mdp \
        -c equi.gro \
        -t equi.cpt \
        -p topol.top \
        -n index_multicv.ndx \
        -o us.tpr \
        -maxwarn 2
fi
if [[ ! -f us.gro ]]; then
    run_gmx mdrun -v -deffnm us -cpi us.cpt \
        -px us_pullx.xvg -pf us_pullf.xvg \
        -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on \
        -nb gpu -pme gpu -bonded gpu
fi

echo "=== Manual US throughput (${WIN_ID}) ==="
grep -E "Performance:" "${WIN_DIR}/us.log" || true

# Export PBC-centered 51-frame protein trajectory for visual and geometric checks
if [[ ! -f us_protein_51f.pdb ]]; then
    printf "r 648-678\nq\n" | run_gmx make_ndx -f us.tpr -o index_pbc.ndx
    printf "r_648-678\nProtein\n" | run_gmx trjconv -s us.tpr -f us.xtc -n index_pbc.ndx -pbc mol -center -ur compact -skip 10 -o us_protein_51f.pdb
fi

date
echo "Manual US Stage 2 complete for ${WIN_ID}."
