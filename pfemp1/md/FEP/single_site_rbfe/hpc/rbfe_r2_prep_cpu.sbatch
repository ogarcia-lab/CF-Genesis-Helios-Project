#!/usr/bin/env bash
#SBATCH -J rbfe_r2_prep
#SBATCH -p compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH -t 1:00:00
#SBATCH --array=1-6%6
#SBATCH --no-requeue
#SBATCH -o logs/rbfe_r2_prep_%A_%a.out
#SBATCH -e logs/rbfe_r2_prep_%A_%a.err

# Round 2 Stage 1 (CPU): Build pmx AMBER99SB*-ILDN hybrid structures and topologies for
# N97L, L50M, and L90Q (inputs/mutations_r2.csv) into runs_r2/, enforce Q90.NE2 orientation
# toward A:N648.O on L90Q/complex, audit disulfides/dummies/charge neutrality, solvate, and EM.
#
# Usage (from pfemp1/md/FEP/single_site_rbfe):
#   mkdir -p logs
#   sbatch hpc/rbfe_r2_prep_cpu.sbatch $(pwd)

set -euo pipefail

RUN_DIR="${1:?usage: sbatch hpc/rbfe_r2_prep_cpu.sbatch <run_dir>}"
RUN_DIR="$(python3 -c "import os; print(os.path.abspath('${RUN_DIR}'))")"

source "${RUN_DIR}/hpc/gmx_env.sh"

resolve_pmx_python() {
    if [[ -n "${PMX_PYTHON:-}" ]] && [[ -x "${PMX_PYTHON}" ]]; then
        echo "${PMX_PYTHON}"
        return 0
    fi
    if [[ -x "${HOME}/.conda/envs/pmx_env/bin/python" ]]; then
        echo "${HOME}/.conda/envs/pmx_env/bin/python"
        return 0
    fi
    if command -v conda >/dev/null 2>&1; then
        local cbase
        cbase="$(conda info --base)"
        if [[ -x "${cbase}/envs/pmx_env/bin/python" ]]; then
            echo "${cbase}/envs/pmx_env/bin/python"
            return 0
        fi
    fi
    for cand in "${HOME}/miniconda3/envs/pmx_env/bin/python" "${HOME}/anaconda3/envs/pmx_env/bin/python"; do
        if [[ -x "${cand}" ]]; then
            echo "${cand}"
            return 0
        fi
    done
    local def_py
    def_py="$(command -v python3)"
    if "${def_py}" -c "import pmx" >/dev/null 2>&1; then
        echo "${def_py}"
        return 0
    fi
    return 1
}

if ! PMX_PYTHON="$(resolve_pmx_python)"; then
    echo "ERROR: Could not locate a Python interpreter with pmx installed." >&2
    echo "Run 'bash hpc/install_pmx_env.sh' once on the login node, or export PMX_PYTHON." >&2
    exit 1
fi
PMX_BIN_DIR="$(dirname "${PMX_PYTHON}")"
echo "Using PMX_PYTHON=${PMX_PYTHON}"

MANIFEST="${RUN_DIR}/inputs/mutations_r2.csv"
EM_MDP="${RUN_DIR}/mdp/em_neutral.mdp"
HYB_PY="${RUN_DIR}/scripts/build_hybrid_pmx.py"
ORIENT_PY="${RUN_DIR}/scripts/orient_amide_pmx.py"
CORE_PDB="${RUN_DIR}/inputs/dp4_14464_core_start.pdb"
FREE_PDB="${RUN_DIR}/inputs/dp4_14464_free_start.pdb"

for req in "${MANIFEST}" "${EM_MDP}" "${HYB_PY}" "${ORIENT_PY}" "${CORE_PDB}" "${FREE_PDB}"; do
    if [[ ! -f "${req}" ]]; then
        echo "Missing required file: ${req}" >&2
        exit 1
    fi
done

TASK_LINE="$("${PMX_PYTHON}" - "${MANIFEST}" "${SLURM_ARRAY_TASK_ID}" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], newline="")))
idx = int(sys.argv[2]) - 1
if idx < 0 or idx >= len(rows):
    raise SystemExit(f"Array index {sys.argv[2]} out of range (1..{len(rows)})")
r = rows[idx]
print(r["mut_id"], r["leg"], r["chain"], r["resid"], r["wt_aa"], r["mut_aa"])
PY
)"
read -r MUT_ID LEG CHAIN RESID WT_AA MUT_AA <<< "${TASK_LINE}"

FF_INFO="$("${PMX_PYTHON}" "${HYB_PY}" locate_ff)"
read -r PMX_FF_DIR FF_NAME <<< "${FF_INFO}"

PREP_DIR="${RUN_DIR}/runs_r2/${MUT_ID}/${LEG}/00-prep"
mkdir -p "${PREP_DIR}"
cd "${PREP_DIR}"

echo "HOST=$(hostname)  TASK=${SLURM_ARRAY_TASK_ID}  MUT=${MUT_ID}  LEG=${LEG}  FF=${FF_NAME}"
echo "PMX_FF_DIR=${PMX_FF_DIR}"
date

rm -rf "${PREP_DIR}/${FF_NAME}.ff"
cp -r "${PMX_FF_DIR}" "${PREP_DIR}/${FF_NAME}.ff"

HYB_RES="${WT_AA}2${MUT_AA}"
PMX_RESIDUETYPES="$(dirname "${PMX_FF_DIR}")/residuetypes.dat"
if [[ -f "${PMX_RESIDUETYPES}" ]]; then
    cp "${PMX_RESIDUETYPES}" "${PREP_DIR}/residuetypes.dat"
else
    singularity exec -B /home,/scratch,/tgen_labs,/tmp "${GMX_SIF}" \
        cat /opt/gromacs/2026.3/share/gromacs/top/residuetypes.dat > "${PREP_DIR}/residuetypes.dat"
fi
if ! grep -q "^${HYB_RES}[[:space:]]" "${PREP_DIR}/residuetypes.dat"; then
    printf "%s Protein\n" "${HYB_RES}" >> "${PREP_DIR}/residuetypes.dat"
fi

export GMXLIB="${PREP_DIR}"
export SINGULARITYENV_GMXLIB="${PREP_DIR}:/opt/gromacs/2026.3/share/gromacs/top"

rm -f wt_*.pdb wt_*.top wt_*.itp posre*.itp mut_*.pdb conf.gro box.gro solv.gro \
      ions.gro topol.top topol_hyb.top topol_*.itp tmp_ions.tpr em0.* \#*

run_gmx pdb2gmx \
    -f "${FREE_PDB}" \
    -o wt_chainB_amber.pdb \
    -p wt_b.top \
    -i wt_b_posre.itp \
    -ff "${FF_NAME}" \
    -water tip3p \
    -ignh

COMPLEX_ARGS=()
MUT_PDB="mut_chainB.pdb"
if [[ "${LEG}" == "complex" ]]; then
    awk '/^ATOM/ && substr($0,22,1)=="A" {print} /^TER/ {next} /^END/ {next} END {print "TER"; print "END"}' \
        "${CORE_PDB}" > wt_chainA_raw.pdb
    run_gmx pdb2gmx \
        -f wt_chainA_raw.pdb \
        -o wt_chainA_amber.pdb \
        -p wt_a.top \
        -i wt_a_posre.itp \
        -ff "${FF_NAME}" \
        -water tip3p \
        -ignh
    COMPLEX_ARGS=(--complex_chain_a wt_chainA_amber.pdb --out_complex mut_complex.pdb)
    MUT_PDB="mut_complex.pdb"
fi

"${PMX_PYTHON}" "${HYB_PY}" mutate_chain_b \
    --in_pdb wt_chainB_amber.pdb \
    --out_pdb mut_chainB.pdb \
    --resid "${RESID}" \
    --wt_aa "${WT_AA}" \
    --mut_aa "${MUT_AA}" \
    --ff "${FF_NAME}" \
    "${COMPLEX_ARGS[@]}"

# Pre-stage orientation check: place Q90.NE2 (donor) closer to A:N648.O than Q90.OE1
if [[ "${MUT_ID}" == "L90Q" ]] && [[ "${LEG}" == "complex" ]]; then
    python3 "${ORIENT_PY}" \
        --pdb mut_complex.pdb \
        --chain B \
        --resid 90 \
        --target_chain A \
        --target_resid 648 \
        --target_atom O
fi

run_gmx pdb2gmx \
    -f "${MUT_PDB}" \
    -o conf.gro \
    -p topol.top \
    -i posre.itp \
    -ff "${FF_NAME}" \
    -water tip3p

if [[ -x "${PMX_BIN_DIR}/pmx" ]]; then
    "${PMX_BIN_DIR}/pmx" gentop -p topol.top -o topol_hyb.top -ff "${FF_NAME}"
else
    "${PMX_PYTHON}" -m pmx.scripts.generate_hybrid_topology -p topol.top -o topol_hyb.top -ff "${FF_NAME}"
fi

"${PMX_PYTHON}" "${HYB_PY}" verify_topol \
    --top topol_hyb.top \
    --leg "${LEG}" \
    --expected_chain_a_ss 5

run_gmx editconf -f conf.gro -o box.gro -c -d 1.2 -bt dodecahedron
run_gmx solvate -cp box.gro -cs spc216.gro -p topol_hyb.top -o solv.gro
run_gmx grompp -f "${EM_MDP}" -c solv.gro -p topol_hyb.top -o tmp_ions.tpr -maxwarn 1
printf "SOL\n" | run_gmx genion -s tmp_ions.tpr -p topol_hyb.top -o ions.gro -neutral -conc 0.15
rm -f tmp_ions.tpr \#*

run_gmx grompp -f "${EM_MDP}" -c ions.gro -r ions.gro -p topol_hyb.top -o em0.tpr
run_gmx mdrun -v -deffnm em0 -ntmpi 1 -ntomp "${SLURM_CPUS_PER_TASK:-8}" -pin on

if [[ ! -f "${PREP_DIR}/em0.gro" ]]; then
    echo "ERROR: Initial EM failed for ${MUT_ID}/${LEG}: missing em0.gro" >&2
    exit 1
fi

date
echo "Round 2 Stage 1 RBFE prep complete for ${MUT_ID}/${LEG}"
