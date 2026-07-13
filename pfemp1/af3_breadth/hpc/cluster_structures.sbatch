#!/usr/bin/env bash
#SBATCH -J bind_cluster
#SBATCH -p compute                 # general CPU partition (14-day limit); NOT overflow (4-h cap)
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 24:00:00                # US-align all-vs-all is the long pole; well inside compute's limit
#SBATCH -o logs/cluster_%j.out
#SBATCH -e logs/cluster_%j.err
#
# Redundancy clustering of the minibinder designs -- multi-method, structure AND sequence.
#
# Goal: minibinders are cheap to generate and expensive to make in the lab, so collapse
# near-identical designs and keep ONE representative per group. We run several standard
# algorithms on a shared pairwise distance matrix and take the consensus -- groups all methods
# agree on are really redundant.
#
# The designs have no standalone coordinates (Latent-X sent sequences only); the only structures
# are the AF3 breadth-screen complexes (chain A = variant, chain B = minibinder). So:
#
#   1. extract_binder_chains.py   one representative complex per binder -> chain B PDB + mean pLDDT
#   2. gate                       drop low-confidence structures (MIN_PLDDT) before clustering
#   3. build_distance_matrix.py   all-vs-all US-align (TM + RMSD) and MMseqs2 (sequence identity)
#                                 -> .npy matrices + nearest-neighbour histograms (pick cutoffs here)
#   4. cluster_redundancy.py      DBSCAN / agglomerative / GROMOS / k-medoids on each matrix
#   5. compare_clusterings.py     cross-method + struct-vs-seq agreement, consensus, and the
#                                 non-redundant representative list = what to synthesise
#
# Usage (from the breadth run dir, e.g. .../pfemp1/af3_breadth):
#   mkdir -p logs
#   sbatch hpc/cluster_structures.sbatch \
#       /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs
#
# Cheap to re-run the clustering with different cutoffs once you've SEEN the histograms:
# the matrices are the expensive part; re-run steps 4-5 by hand (or RESUME_FROM=cluster) with
# tuned CUTOFF_* and it reuses 07_cluster/dist_*.npy.
#
# --- knobs (all [verify] -- read the real values off the step-3 histograms) -----------------
#   MIN_PLDDT   gate: keep structures with mean chain-B pLDDT >= this   (default 70 = "confident")
#   CUTOFF_TM   redundancy distance on 1-TM   (default 0.10 = TM >= 0.90)
#   CUTOFF_RMSD redundancy distance in Angstrom (default 2.0)
#   CUTOFF_SEQ  redundancy distance on 1-identity (default 0.10 = 90% identity)
#   CONSENSUS   fraction of methods that must co-group two designs (default 0.5)
#   REF_VARIANT representative fold to take chain B from (default on-target hb3var03)
#
# SCALING NOTE: US-align `-dir` all-vs-all is single-threaded and O(N^2). At the current ~5,291
# binders (~14M pairs) expect a few hours; run it on `compute` (14-day limit), NOT `overflow` (4 h).
# For the full 21,759 set, switch the structural matrix to the foldseek fast path (see README) --
# do NOT US-align 237M pairs.
set -euo pipefail

AF3_OUT="${1:?usage: sbatch hpc/cluster_structures.sbatch <05_af3/outputs dir> [out_dir]}"
OUT_DIR="${2:-07_cluster}"
# The run dir is where sbatch was invoked (must be the breadth run dir, e.g. .../af3_breadth).
# Do NOT derive it from "$0": Slurm copies the batch script to a spool dir, so $0 points there,
# not at the repo. Fall back to $PWD when run outside Slurm (e.g. bash hpc/cluster_structures.sbatch).
RUN_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "${RUN_DIR}"
if [[ ! -f scripts/extract_binder_chains.py ]]; then
    echo "ERROR: run dir '${RUN_DIR}' is not the breadth run dir (no scripts/extract_binder_chains.py)."
    echo "Submit from .../pfemp1/af3_breadth:  cd .../pfemp1/af3_breadth && sbatch hpc/cluster_structures.sbatch <05_af3/outputs>"
    exit 1
fi
mkdir -p logs "${OUT_DIR}"

# --- python environment ---------------------------------------------------------------------
# Batch jobs do NOT inherit your interactive shell aliases (e.g. `rfd3`), so activate the analysis
# env here. The repo ships a self-contained one (../../environment.yml) that has numpy +
# scikit-learn AND the USalign/mmseqs binaries. Create it once, then this Just Works:
#     conda env create -f environment.yml
# Override the name if yours differs:  CLUSTER_ENV=<env> sbatch ...
CLUSTER_ENV="${CLUSTER_ENV:-helios}"
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "${CLUSTER_ENV}" \
        || { echo "ERROR: could not 'conda activate ${CLUSTER_ENV}'. Create it (conda env create -f"\
             "${RUN_DIR%/pfemp1/af3_breadth}/environment.yml) or set CLUSTER_ENV=<env>."; exit 1; }
fi
echo "python: $(command -v python3)"
python3 - <<'PYCHK'
import importlib.util, sys
missing = [m for m in ("numpy", "sklearn") if importlib.util.find_spec(m) is None]
if missing:
    sys.stderr.write("ERROR: missing python deps: %s\n" % ", ".join(missing))
    sys.stderr.write("Create the shipped env:  conda env create -f environment.yml  (or set CLUSTER_ENV)\n")
    sys.exit(1)
print("python deps OK (numpy, scikit-learn)")
PYCHK

MIN_PLDDT="${MIN_PLDDT:-70}"
CUTOFF_TM="${CUTOFF_TM:-0.10}"
CUTOFF_RMSD="${CUTOFF_RMSD:-2.0}"
CUTOFF_SEQ="${CUTOFF_SEQ:-0.10}"
CONSENSUS="${CONSENSUS:-0.5}"
REF_VARIANT="${REF_VARIANT:-cidra1-4-hb3var03-hb3}"
RESUME_FROM="${RESUME_FROM:-extract}"     # extract | matrix | cluster
THREADS="${SLURM_CPUS_PER_TASK:-8}"
BINDERS="${RUN_DIR}/inputs/binders.csv"
PREFIX="${OUT_DIR}/dist"

echo "==== redundancy clustering  host=$(hostname)  start=$(date) ===="
echo "AF3_OUT=${AF3_OUT}  OUT_DIR=${OUT_DIR}"
echo "MIN_PLDDT=${MIN_PLDDT}  CUTOFF_TM=${CUTOFF_TM}  CUTOFF_RMSD=${CUTOFF_RMSD}  CUTOFF_SEQ=${CUTOFF_SEQ}  CONSENSUS=${CONSENSUS}"

need_tool () {  # name install-hint
    command -v "$1" >/dev/null 2>&1 && return 0
    module load "$1" 2>/dev/null || true
    command -v "$1" >/dev/null 2>&1 && return 0
    conda activate "$1" 2>/dev/null || true
    command -v "$1" >/dev/null 2>&1 && return 0
    echo "ERROR: '$1' not on PATH. $2"; exit 1
}

# ---- 1. extract chain B (one representative complex per binder) -----------------------------
if [[ "${RESUME_FROM}" == "extract" ]]; then
    echo; echo ">> [1/5] extract chain B + mean pLDDT  ($(date))"
    python3 scripts/extract_binder_chains.py \
        --af3_out_dir "${AF3_OUT}" --out_dir "${OUT_DIR}" --ref_variant "${REF_VARIANT}"
fi

# ---- 2. confidence gate --------------------------------------------------------------------
echo; echo ">> [2/5] gate on binder pLDDT >= ${MIN_PLDDT}"
GATED="${OUT_DIR}/gated_ids.txt"
awk -F, -v thr="${MIN_PLDDT}" 'NR>1 && $7!="" && $7+0>=thr {print $1}' \
    "${OUT_DIR}/extracted_index.csv" > "${GATED}"
N_ALL=$(($(wc -l < "${OUT_DIR}/extracted_index.csv") - 1))
N_GATE=$(wc -l < "${GATED}")
echo "kept ${N_GATE} of ${N_ALL} designs (mean chain-B pLDDT >= ${MIN_PLDDT})"
[[ "${N_GATE}" -gt 2 ]] || { echo "ERROR: <3 structures passed the gate"; exit 1; }

# ---- 3. distance matrices (the shared substrate) -------------------------------------------
if [[ "${RESUME_FROM}" == "extract" || "${RESUME_FROM}" == "matrix" ]]; then
    echo; echo ">> [3/5] distance matrices  ($(date))"
    need_tool USalign "It's in the shipped env (conda env create -f environment.yml); else https://zhanggroup.org/US-align/ ."
    need_tool mmseqs  "It's in the shipped env (conda env create -f environment.yml)."
    python3 scripts/build_distance_matrix.py --mode structural \
        --pdb_dir "${OUT_DIR}/pdbs" --ids "${GATED}" --out_prefix "${PREFIX}" --threads "${THREADS}"
    python3 scripts/build_distance_matrix.py --mode sequence \
        --binders "${BINDERS}" --ids "${GATED}" --out_prefix "${PREFIX}" --threads "${THREADS}"
    echo; echo ">> LOOK AT THESE before trusting the cutoffs:"
    echo "     ${PREFIX}_structural_tm_hist.txt  ${PREFIX}_structural_rmsd_hist.txt  ${PREFIX}_sequence_hist.txt"
fi

# ---- 4. cluster each matrix with every method ----------------------------------------------
echo; echo ">> [4/5] clustering  ($(date))"
python3 scripts/cluster_redundancy.py --matrix "${PREFIX}_structural_tm.npy" \
    --ids "${PREFIX}_ids.txt" --cutoff "${CUTOFF_TM}" --pdb_dir "${OUT_DIR}/pdbs" \
    --out_dir "${OUT_DIR}/clustering_structural_tm"
python3 scripts/cluster_redundancy.py --matrix "${PREFIX}_structural_rmsd.npy" \
    --ids "${PREFIX}_ids.txt" --cutoff "${CUTOFF_RMSD}" --pdb_dir "${OUT_DIR}/pdbs" \
    --out_dir "${OUT_DIR}/clustering_structural_rmsd"
python3 scripts/cluster_redundancy.py --matrix "${PREFIX}_sequence.npy" \
    --ids "${PREFIX}_ids.txt" --cutoff "${CUTOFF_SEQ}" --pdb_dir "${OUT_DIR}/pdbs" \
    --out_dir "${OUT_DIR}/clustering_sequence"

# ---- 5. consensus across methods + struct-vs-seq -> the non-redundant set ------------------
echo; echo ">> [5/5] consensus + non-redundant representatives  ($(date))"
MEMB=(); LABS=()
for mat in structural_tm structural_rmsd sequence; do
    for meth in dbscan agglomerative gromos kmedoids; do
        f="${OUT_DIR}/clustering_${mat}/${meth}/membership.csv"
        [[ -f "$f" ]] && { MEMB+=("$f"); LABS+=("${mat}_${meth}"); }
    done
done
python3 scripts/compare_clusterings.py \
    --memberships "${MEMB[@]}" --labels "${LABS[@]}" \
    --out_prefix "${OUT_DIR}/consensus" --consensus "${CONSENSUS}" \
    --binders "${BINDERS}" --index "${OUT_DIR}/extracted_index.csv" \
    --rep_matrix "${PREFIX}_structural_tm.npy" --rep_ids "${PREFIX}_ids.txt"

echo
echo "Deliverables (small -- copy these home):"
echo "  ${OUT_DIR}/consensus_nonredundant_representatives.csv   <- the set to synthesise"
echo "  ${OUT_DIR}/consensus_agreement.csv                      <- do the methods / struct vs seq agree"
echo "  ${OUT_DIR}/clustering_*/*/centers/                      <- medoid PDBs for slides"
echo "  ${PREFIX}_*_hist.txt                                    <- distance distributions (cutoff choice)"
echo "==== end=$(date) ===="
