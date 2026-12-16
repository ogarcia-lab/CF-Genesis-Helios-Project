#!/usr/bin/env bash
#SBATCH -J md_nat5_prep
#SBATCH -p compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH -t 2:00:00
#SBATCH --no-requeue
#SBATCH -o logs/md_nat5_prep_%j.out
#SBATCH -e logs/md_nat5_prep_%j.err

# System 5 (CPU): Prepare AMBER99SB-ILDN/TIP3P topology + 150 mM NaCl + EM for
# DP4_15715__hb3var03_native_1_719 (719-aa HB3VAR03 1-719 + DP4_15715) after native AF3 QC passes.
#
# Usage (from pfemp1/md/pilot5_20ns, after inspecting 06_metrics/native_af3_qc.csv):
#   sbatch hpc/md_native5_cpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/md_native5_cpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

SYS_ID="DP4_15715__hb3var03_native_1_719"
CIF_PATH="${2:-${RUN_DIR}/af3_native/05_af3/outputs/complex/dp4-15715__hb3var03-1-719/dp4-15715__hb3var03-1-719_model.cif}"
EM_MDP="${RUN_DIR}/mdp/em.mdp"
PREP_PY="${RUN_DIR}/scripts/prep_pdb_for_gmx.py"

for req in "${CIF_PATH}" "${EM_MDP}" "${PREP_PY}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

SYS_DIR="${RUN_DIR}/${SYS_ID}"
PREP_DIR="${SYS_DIR}/00-prep"
EM_DIR="${SYS_DIR}/01-em+equi/em"
mkdir -p "${PREP_DIR}" "${EM_DIR}" "${RUN_DIR}/logs"

echo "HOST=$(hostname)  SYS_ID=${SYS_ID}  CIF=${CIF_PATH}"
date

python3 "${PREP_PY}" prep \
    --cif "${CIF_PATH}" \
    --out_pdb "${PREP_DIR}/complex_init.pdb" \
    --mode native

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

# Verify Chain B stays reduced (0 disulfides) and report exact Chain A SG-SG disulfide bonds.
python3 - "${PREP_DIR}" <<'PY'
import re, sys
from pathlib import Path
top_dir = Path(sys.argv[1])
if "[ intermolecular_interactions ]" in (top_dir / "topol.top").read_text():
    raise SystemExit("Unexpected intermolecular disulfide in topol.top")
def ss_pairs(p):
    sg_to_res = {}
    pairs = set()
    sec = ""
    for raw in p.read_text().splitlines():
        s = raw.split(";", 1)[0].strip()
        if not s: continue
        m = re.match(r"^\[\s*([^\]]+?)\s*\]$", s)
        if m:
            sec = m.group(1).strip().lower()
            continue
        ps = s.split()
        if sec == "atoms" and len(ps) >= 5 and ps[4] == "SG":
            sg_to_res[int(ps[0])] = int(ps[2])
        elif sec == "bonds" and len(ps) >= 2:
            a1, a2 = int(ps[0]), int(ps[1])
            if a1 in sg_to_res and a2 in sg_to_res:
                r1, r2 = sg_to_res[a1], sg_to_res[a2]
                pairs.add((min(r1, r2), max(r1, r2)))
    return sorted(pairs)
a_ss = ss_pairs(top_dir / "topol_Protein_chain_A.itp")
b_ss = ss_pairs(top_dir / "topol_Protein_chain_B.itp")
if len(a_ss) < 5:
    raise SystemExit(f"Expected >= 5 Chain A disulfides, found {a_ss}")
if b_ss:
    raise SystemExit(f"Chain B must have 0 disulfides, found {b_ss}")
print(f"Verified native disulfides: Chain A = {len(a_ss)} SG-SG bonds {a_ss}, Chain B = 0")
PY

run_gmx editconf -f complex.gro -o box.gro -c -d 1.2 -bt dodecahedron
run_gmx solvate -cp box.gro -cs spc216.gro -p topol.top -o solv.gro
run_gmx grompp -f "${EM_MDP}" -c solv.gro -p topol.top -o tmp_ions.tpr -maxwarn 1
printf "SOL\n" | run_gmx genion -s tmp_ions.tpr -p topol.top -o prep.gro -neutral -conc 0.15
rm -f tmp_ions.tpr \#*

cd "${EM_DIR}"
run_gmx grompp -f "${EM_MDP}" -c "${PREP_DIR}/prep.gro" -r "${PREP_DIR}/prep.gro" -p "${PREP_DIR}/topol.top" -o em.tpr
run_gmx mdrun -v -deffnm em -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on

date
echo "System 5 prep + EM complete."
