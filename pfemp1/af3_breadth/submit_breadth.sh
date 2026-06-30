#!/usr/bin/env bash
# One-command driver for the breadth screen on Gemini. The pull-and-go path:
#
#   git pull
#   cd pfemp1/af3_breadth
#   ./submit_breadth.sh          # writes the manifest, prints the sbatch line
#   ./submit_breadth.sh --go     # ...and submits the throttled array
#
# No million-file pre-emit: each array task materializes only its own ~100 JSONs by pair
# index (see hpc/af3_array.sbatch). This step just writes the manifest (the pred_id ->
# binder/variant map that extract_iptm.py reads) and computes the array size. The array
# skips finished folds (_DONE / output CIF), so it's safe to re-run after a partial run.
# Knobs via env: THROTTLE (max concurrent tasks, default 50), SEED (default 1),
# BINDERS / PANEL (input paths).
set -euo pipefail
cd "$(dirname "$0")"   # -> pfemp1/af3_breadth/

BINDERS="${BINDERS:-inputs/binders.csv}"
PANEL="${PANEL:-inputs/variants/panel.fasta}"
THROTTLE="${THROTTLE:-50}"
SEED="${SEED:-1}"

[[ -f "$BINDERS" ]] || { echo "ERROR: missing $BINDERS  (build it: scripts/lx_to_binders_csv.py)"; exit 1; }
[[ -f "$PANEL"   ]] || { echo "ERROR: missing $PANEL  (build it: scripts/panel_xlsx_to_fasta.py)"; exit 1; }

# Slurm opens the #SBATCH -o logs/... files BEFORE the job script runs, so logs/ must exist
# at submit time (the in-script mkdir is too late for the array tasks' own stdout/err).
mkdir -p logs 05_af3

NB=$(python3 -c "import csv;print(sum(1 for _ in csv.reader(open('$BINDERS')))-1)")
NV=$(grep -c '^>' "$PANEL")
NPAIRS=$(( NB * NV ))
N=$(( (NPAIRS + 99) / 100 ))

echo ">> ${NB} binders x ${NV} variants = ${NPAIRS} pairs -> ${N} array tasks (100 folds each)"
echo ">> writing manifest (fast; the pred_id -> binder/variant map)"
python3 scripts/emit_af3_jsons.py \
    --binders "$BINDERS" --variants "$PANEL" \
    --manifest 05_af3/inputs_manifest.csv --manifest-only

CMD="sbatch --array=1-${N}%${THROTTLE} hpc/af3_array.sbatch $(pwd)"
echo
echo ">> throttled to ${THROTTLE} concurrent tasks:"
echo "   ${CMD}"
if [[ "${1:-}" == "--go" ]]; then
    echo ">> submitting..."
    eval "$CMD"
else
    echo "   (re-run with --go to submit, or copy the line above)"
fi
