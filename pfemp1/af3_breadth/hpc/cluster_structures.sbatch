#!/usr/bin/env bash
#SBATCH -J bind_cluster
#SBATCH -p overflow                # CPU partition   [verify] the right CPU queue for this lab
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o logs/cluster_%j.out
#SBATCH -e logs/cluster_%j.err
#
# Structural clustering of the minibinder designs.
#
# The designs have no standalone coordinates -- Latent-X sent sequences only (its `binder_file`
# column points at LX-side uploads we never received). The only structures we have are the AF3
# breadth-screen complexes, chain A = variant / chain B = minibinder. So:
#
#   1. extract_binder_chains.py  one representative fold per binder -> chain B -> a single-chain PDB
#   2. foldseek easy-cluster     structural clustering of those PDBs
#   3. summarize_clusters.py     cluster sizes + membership CSVs
#
# Usage (run from the breadth run dir, e.g. .../pfemp1/af3_breadth):
#   mkdir -p logs
#   sbatch hpc/cluster_structures.sbatch \
#       /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs
#
# Optional second arg = output dir (default 07_cluster). Env knobs (see "the two real
# parameters" below): TM_THRESH, COV, ALN_TYPE, REF_VARIANT.
#
# Safe to re-run: extraction overwrites its PDBs, foldseek overwrites its outputs.
set -euo pipefail

AF3_OUT="${1:?usage: sbatch hpc/cluster_structures.sbatch <05_af3/outputs dir> [out_dir]}"
OUT_DIR="${2:-07_cluster}"
RUN_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${RUN_DIR}"
mkdir -p logs

# ---- the two real parameters (no silent choices; both are worth a sweep) --------------------
# TM_THRESH  TM-score at/above which two designs are "the same fold". 0.5 is the conventional
#            same-fold cut (Xu & Zhang 2010); tighten to 0.6-0.7 for finer structural bins.
# COV        alignment coverage required. All designs are 103 aa, so coverage is not the
#            discriminator here -- TM_THRESH is.
# ALN_TYPE   1 = TM-align (slower, what the TM threshold actually means)
#            2 = foldseek 3Di+AA (default, much faster; TM threshold is then approximate)
TM_THRESH="${TM_THRESH:-0.5}"
COV="${COV:-0.8}"
ALN_TYPE="${ALN_TYPE:-1}"
REF_VARIANT="${REF_VARIANT:-cidra1-4-hb3var03-hb3}"   # on-target 8VDL HB3VAR03 CIDRa1.4
THREADS="${SLURM_CPUS_PER_TASK:-8}"

FS_DIR="${OUT_DIR}/foldseek"
FS_PREFIX="${FS_DIR}/binders"
TMP_DIR="${OUT_DIR}/_tmp"
mkdir -p "${FS_DIR}" "${TMP_DIR}"

echo "==== structural clustering  host=$(hostname)  start=$(date) ===="
echo "AF3_OUT   = ${AF3_OUT}"
echo "OUT_DIR   = ${OUT_DIR}"
echo "TM_THRESH = ${TM_THRESH}   COV = ${COV}   ALN_TYPE = ${ALN_TYPE}   REF = ${REF_VARIANT}"

# ---- foldseek must be on PATH --------------------------------------------------------------
# [verify] how foldseek is provided on Gemini -- try a module, then a conda env, then fail loud.
if ! command -v foldseek >/dev/null 2>&1; then
    module load foldseek 2>/dev/null || true
fi
if ! command -v foldseek >/dev/null 2>&1; then
    conda activate foldseek 2>/dev/null || true
fi
if ! command -v foldseek >/dev/null 2>&1; then
    echo "ERROR: foldseek not on PATH."
    echo "Install once (a few minutes), then resubmit:"
    echo "    conda create -y -n foldseek -c conda-forge -c bioconda foldseek"
    echo "  or the static binary:"
    echo "    wget https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz && tar xzf foldseek-linux-avx2.tar.gz"
    echo "    export PATH=\$PWD/foldseek/bin:\$PATH"
    exit 1
fi
echo "foldseek: $(command -v foldseek)  ($(foldseek version 2>/dev/null || echo 'version?'))"

# ---- 1. one single-chain PDB per binder ----------------------------------------------------
echo
echo ">> [1/3] extracting chain B (minibinder) from one representative complex per binder  ($(date))"
python3 scripts/extract_binder_chains.py \
    --af3_out_dir "${AF3_OUT}" \
    --out_dir     "${OUT_DIR}" \
    --ref_variant "${REF_VARIANT}"

N_PDB=$(find "${OUT_DIR}/pdbs" -name '*.pdb' | wc -l)
echo "binder PDBs: ${N_PDB}"
[[ "${N_PDB}" -gt 1 ]] || { echo "ERROR: need >1 structure to cluster"; exit 1; }

# ---- 2. foldseek ---------------------------------------------------------------------------
echo
echo ">> [2/3] foldseek easy-cluster  ($(date))"
foldseek easy-cluster \
    "${OUT_DIR}/pdbs" \
    "${FS_PREFIX}" \
    "${TMP_DIR}" \
    --alignment-type "${ALN_TYPE}" \
    --tmscore-threshold "${TM_THRESH}" \
    -c "${COV}" \
    --cov-mode 0 \
    --cluster-mode 0 \
    --threads "${THREADS}"

# ---- 3. the tables we reason about ---------------------------------------------------------
echo
echo ">> [3/3] summarizing  ($(date))"
python3 scripts/summarize_clusters.py \
    --cluster_tsv "${FS_PREFIX}_cluster.tsv" \
    --out_prefix  "${OUT_DIR}/clusters"

rm -rf "${TMP_DIR}"
echo
echo "Outputs (small -- these are the ones to copy home):"
echo "  ${OUT_DIR}/clusters_sizes.csv        cluster_id,cluster_rep,cluster_size"
echo "  ${OUT_DIR}/clusters_membership.csv   binder_id -> cluster"
echo "  ${OUT_DIR}/extracted_index.csv       which complex each binder's structure came from"
echo "==== end=$(date) ===="
