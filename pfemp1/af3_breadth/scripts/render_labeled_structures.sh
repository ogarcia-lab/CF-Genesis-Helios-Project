#!/usr/bin/env bash
# Render the labelled structures exported by annotate_design_map.py into a montage that lines up with
# the boxed clusters on the map: C1..CN (cluster centers) + OUT (the distant design).
#
# Local step -- needs VMD + Tachyon (the vmd-molecular-render recipe) + ImageMagick. Input is the
# <out_dir> of annotate_design_map.py, which contains structures/labels.csv and structures/<label>_<id>.pdb.
#
# Usage:
#   scripts/render_labeled_structures.sh 07_cluster/characterization/rmsd_annotated [out.png]
set -euo pipefail

DIR="${1:?usage: render_labeled_structures.sh <annotate_design_map out_dir> [out.png]}"
OUT_PNG="${2:-${DIR}/cluster_structures.png}"

VMD="${VMD:-/Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64}"
TACHYON="${TACHYON:-/Applications/VMD.app/Contents/vmd2/lib/tachyon_MACOSXARM64}"
export VMDDIR="${VMDDIR:-/Applications/VMD.app/Contents/vmd2/lib}"
TCL="${TCL:-$HOME/.claude/skills/vmd-molecular-render/render_structure.tcl}"
FONT="${FONT:-/System/Library/Fonts/Supplemental/Arial.ttf}"
TILE="${TILE:-3x2}"

labels_csv="${DIR}/structures/labels.csv"
[[ -f "$labels_csv" ]] || { echo "no ${labels_csv} (run annotate_design_map.py first)"; exit 1; }

W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT
labs=(); bids=(); szs=(); roles=()
while IFS=, read -r lab bid sz role x y; do
    [[ "$lab" == "label" ]] && continue
    labs+=("$lab"); bids+=("$bid"); szs+=("$sz"); roles+=("$role")
done < "$labels_csv"

args=()
for i in "${!labs[@]}"; do
    pdb="${DIR}/structures/${labs[$i]}_${bids[$i]}.pdb"; n=$((i+1))
    # </dev/null so VMD doesn't consume the loop's stdin
    "$VMD" -dispdev text -e "$TCL" -args "$pdb" "$W/p${n}.dat" </dev/null >/dev/null 2>&1
    "$TACHYON" "$W/p${n}.dat" -res 900 900 -aasamples 8 -format TARGA -o "$W/p${n}.tga" >/dev/null 2>&1
    magick "$W/p${n}.tga" -trim +repage -bordercolor white -border 4% "$W/p${n}.png" 2>/dev/null \
        || sips -s format png "$W/p${n}.tga" --out "$W/p${n}.png" >/dev/null 2>&1
    if [[ "${roles[$i]}" == "outlier" ]]; then
        LBL="OUT  (distant design)"
    else
        LBL="${labs[$i]}  (n=${szs[$i]})"
    fi
    args+=( -label "$LBL" "$W/p${n}.png" )
    echo "rendered ${labs[$i]} <- ${bids[$i]}  (${roles[$i]})"
done

montage -font "$FONT" -pointsize 30 -background white -fill black \
    "${args[@]}" -tile "$TILE" -geometry +10+10 "$OUT_PNG"
magick "$OUT_PNG" -bordercolor white -border 2% "$OUT_PNG"
echo "wrote ${OUT_PNG}"
