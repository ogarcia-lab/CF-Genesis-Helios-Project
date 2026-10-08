#!/usr/bin/env bash
# render_all.sh -- regenerate both af3_callouts38 structure figures from the AF3 complexes.
#
#   1. plddt_3panel.png        three complexes coloured by per-residue AF3 confidence. This is the
#                              figure that records WHY the run needs redoing: the 103-aa binders are
#                              confidently folded (pLDDT ~87) and the 252-aa CIDRa1.4 antigen is not
#                              (median ~38, with 200+/252 residues below 50).
#   2. callouts38_monomers.*   contact sheet of all 38 designs (chain B of the on-target fold),
#                              coloured by secondary structure, grouped by assay status.
#
# Inputs are NOT in git -- AF3 outputs live on /tgen_labs (see ../../af3_breadth/HANDLING_OUTPUTS.md).
# Stage them locally first, e.g. into _inbox/callouts38/ (gitignored), then point IN_DIR at it.
#
# Usage:
#   IN_DIR=~/Desktop/projects/minibinder/_inbox/callouts38 \
#   OUT_DIR=~/Desktop/projects/minibinder/_inbox/callouts38/figures \
#   ./render_all.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_DIR="$(cd "$HERE/.." && pwd)"
IN_DIR="${IN_DIR:?set IN_DIR to the staged AF3 outputs (with 05_af3/ and 07_binders/)}"
OUT_DIR="${OUT_DIR:-$IN_DIR/figures}"
WORK="${WORK:-$(mktemp -d)}"

# VMD is usually a shell alias -> invisible to `which` in a non-interactive shell. Use the real
# binary, and VMDDIR MUST be the dir holding scripts/vmd/vmdinit.tcl (.../vmd2/lib, not .../vmd2):
# get it wrong and VMD still renders, but transaxis/transmult are undefined and every coordinate
# rotation silently does nothing.
export VMDDIR="${VMDDIR:-/Applications/VMD.app/Contents/vmd2/lib}"
VMD="${VMD:-$VMDDIR/vmd_MACOSXARM64}"
TACHYON="${TACHYON:-$VMDDIR/tachyon_MACOSXARM64}"
FONT="${FONT:-/System/Library/Fonts/Supplemental/Arial.ttf}"   # IM can't resolve fonts by name on macOS
for b in "$VMD" "$TACHYON" "$FONT"; do [[ -e "$b" ]] || { echo "missing: $b" >&2; exit 1; }; done

mkdir -p "$OUT_DIR" "$WORK/mono"
echo "work dir: $WORK"

# ---- figure 1: three complexes, coloured by confidence -----------------------
PANELS=(dp4-14487 dp4-18945 dp4-25800)
for p in "${PANELS[@]}"; do
    python3 -I "$HERE/cif_to_pdb.py" \
        "$IN_DIR/05_af3/outputs/${p}__cidra1-4-hb3var03-hb3/${p}__cidra1-4-hb3var03-hb3_model.cif" \
        "$WORK/${p}.pdb"
done

VIZ_MODE=plddt "$VMD" -dispdev text -e "$HERE/render_contacts.tcl" \
    -args "$WORK/pl" "${PANELS[@]/#/$WORK/}" >/dev/null 2>&1 || true
for f in "$WORK"/pl_*.dat; do
    "$TACHYON" "$f" -res 1000 1000 -aasamples 8 -format TARGA -o "${f%.dat}.tga" >/dev/null 2>&1
    sips -s format png "${f%.dat}.tga" --out "${f%.dat}.png" >/dev/null
    magick "${f%.dat}.png" -trim +repage -bordercolor white -border 3% "${f%.dat}.png"
done
montage -font "$FONT" -pointsize 26 -background white -fill black \
    -label "DP4_14487  ipTM 0.79\nantigen pLDDT 38  epitope 70" "$WORK/pl_dp4-14487.png" \
    -label "DP4_18945  ipTM 0.52  (best breadth)\nantigen pLDDT 36  epitope 42" "$WORK/pl_dp4-18945.png" \
    -label "DP4_25800  ipTM 0.80\nantigen pLDDT 40  epitope 40" "$WORK/pl_dp4-25800.png" \
    -tile 3x1 -geometry +10+10 "$WORK/plddt_3panel.png"
magick "$WORK/plddt_3panel.png" -resize 1300x "$OUT_DIR/plddt_3panel.png"

# ---- figure 2: contact sheet of all 38 monomers ------------------------------
"$VMD" -dispdev text -e "$HERE/render_monomers.tcl" \
    -args "$WORK/mono" "$IN_DIR"/07_binders/pdbs/*.pdb >/dev/null 2>&1 || true
for f in "$WORK"/mono/*.dat; do
    "$TACHYON" "$f" -res 560 560 -aasamples 6 -format TARGA -o "${f%.dat}.tga" >/dev/null 2>&1
    sips -s format png "${f%.dat}.tga" --out "${f%.dat}.png" >/dev/null 2>&1
    magick "${f%.dat}.png" -trim +repage -bordercolor white -border 4% "${f%.dat}.png"
done

# labels come from the committed metric tables + the staged monomer index
RUN_DIR="$RUN_DIR" IN_DIR="$IN_DIR" WORK="$WORK" FONT="$FONT" python3 -I "$HERE/make_sheet.py" \
    > "$WORK/montage_cmds.sh"
( cd "$WORK" && bash montage_cmds.sh )
cp "$WORK/sheet.png" "$OUT_DIR/callouts38_monomers.png"
magick "$WORK/sheet.png" -page Letter -density 160 "$OUT_DIR/callouts38_monomers.pdf"

echo "wrote:"
ls -la "$OUT_DIR"
