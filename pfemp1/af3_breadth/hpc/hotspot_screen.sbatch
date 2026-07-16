#!/usr/bin/env bash
#SBATCH -p compute                 # CPU partition (14-day limit); this is a CIF-parsing pass, not GPU
#SBATCH -J hotspot_screen
#SBATCH -c 16
#SBATCH --mem=24G
#SBATCH -t 6:00:00
#SBATCH -o logs/hotspot_%j.out
#SBATCH -e logs/hotspot_%j.err
#
# Hotspot-contact screen: for every AF3 fold, min heavy-atom distance from the minibinder (chain B)
# to each residue of the 651-670 conserved epitope (located per-variant by build_hotspot_map.py).
# One pass over the ~222k folds on disk; parallel over cores; resumable (skips pred_ids already in
# the output). Writes 08_hotspot/contacts_long.csv (one row per fold + per-position distances).
#
# Usage (submit from the breadth run dir, e.g. .../pfemp1/af3_breadth):
#   mkdir -p logs
#   sbatch hpc/hotspot_screen.sbatch \
#       /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs
#
# Optional: [2]=manifest (default <outputs>/../inputs_manifest.csv), [3]=out csv. Env: CONTACT (4.5),
# CLUSTER_ENV (helios). Safe to resubmit: already-scored folds are skipped.
set -euo pipefail

AF3_OUT="${1:?usage: sbatch hpc/hotspot_screen.sbatch <05_af3/outputs> [manifest] [out.csv]}"
MANIFEST="${2:-$(dirname "${AF3_OUT%/}")/inputs_manifest.csv}"
OUT="${3:-08_hotspot/contacts_long.csv}"
CONTACT="${CONTACT:-4.5}"

RUN_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "${RUN_DIR}"
[[ -f scripts/hotspot_contact_screen.py ]] || { echo "ERROR: submit from the af3_breadth run dir"; exit 1; }
mkdir -p logs "$(dirname "${OUT}")"

CLUSTER_ENV="${CLUSTER_ENV:-helios}"
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "${CLUSTER_ENV}" || { echo "ERROR: conda activate ${CLUSTER_ENV} failed"; exit 1; }
fi

echo "==== hotspot screen  host=$(hostname)  start=$(date) ===="
echo "AF3_OUT =${AF3_OUT}"
echo "MANIFEST=${MANIFEST}"
echo "OUT     =${OUT}   CONTACT=${CONTACT} A"
[[ -f "${MANIFEST}" ]] || echo "NOTE: manifest not found; will derive binder/variant from fold-dir names."

python3 scripts/hotspot_contact_screen.py \
    --af3_out_dir "${AF3_OUT}" \
    --manifest    "${MANIFEST}" \
    --hotspot_map inputs/hotspot_map.csv \
    --out         "${OUT}" \
    --contact     "${CONTACT}" \
    --threads     "${SLURM_CPUS_PER_TASK:-16}"

echo "==== end=$(date) ===="
echo "Result: ${OUT}  (one row per fold; bring the small summary home, not the 222k-row raw file unless needed)"
