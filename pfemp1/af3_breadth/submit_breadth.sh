#!/usr/bin/env bash
# One-command driver for the breadth screen on Gemini. The pull-and-go path:
#
#   git pull
#   cd pfemp1/af3_breadth
#   ./submit_breadth.sh          # emits the binder x variant JSONs, prints the sbatch line
#   ./submit_breadth.sh --go     # ...and actually submits the throttled array
#
# It only emits JSONs that don't exist yet, and the array skips finished folds (_DONE),
# so it's safe to re-run after a partial run. Knobs via env: THROTTLE (max concurrent
# array tasks, default 50), SEED (AF3 seed, default 1), BINDERS / PANEL (input paths).
set -euo pipefail
cd "$(dirname "$0")"   # -> pfemp1/af3_breadth/

BINDERS="${BINDERS:-inputs/binders.csv}"
PANEL="${PANEL:-inputs/variants/panel.fasta}"
THROTTLE="${THROTTLE:-50}"
SEED="${SEED:-1}"

[[ -f "$BINDERS" ]] || { echo "ERROR: missing $BINDERS  (build it: scripts/lx_to_binders_csv.py)"; exit 1; }
[[ -f "$PANEL"   ]] || { echo "ERROR: missing $PANEL  (drop the 42-variant panel FASTA here first)"; exit 1; }

# Slurm opens the #SBATCH -o logs/... files BEFORE the job script runs, so logs/ must exist
# at submit time (the in-script mkdir is too late for the array tasks' own stdout/err).
mkdir -p logs

echo ">> emitting AF3 JSONs from $BINDERS x $PANEL (seed $SEED)"
python3 scripts/emit_af3_jsons.py \
    --binders  "$BINDERS" \
    --variants "$PANEL" \
    --out_dir  05_af3/inputs \
    --manifest 05_af3/inputs_manifest.csv \
    --seed     "$SEED"

N=$(python3 -c "import math,pathlib;print(math.ceil(len(list(pathlib.Path('05_af3/inputs').glob('*.json')))/100))")
CMD="sbatch --array=1-${N}%${THROTTLE} hpc/af3_array.sbatch $(pwd)"

echo
echo ">> ${N} array tasks (100 folds each), throttled to ${THROTTLE} concurrent:"
echo "   ${CMD}"
if [[ "${1:-}" == "--go" ]]; then
    echo ">> submitting..."
    eval "$CMD"
else
    echo "   (re-run with --go to submit, or copy the line above)"
fi
