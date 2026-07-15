#!/usr/bin/env bash
# Render the largest structural-cluster centers as a labeled montage (figure 6 of the
# clustering characterization). Local step -- needs VMD + Tachyon (the vmd-molecular-render
# recipe) + ImageMagick. The center PDBs come from characterize_clustering.py, which copies the
# medoid of each largest structural-TM cluster into <char_dir>/centers/ with centers_info.csv.
#
# Usage:
#   scripts/render_cluster_centers.sh <char_dir> <out_png>
#   e.g. scripts/render_cluster_centers.sh 07_cluster/characterization \
#            docs/clustering_characterization/figures/cluster_centers.png
#
# Adjust the VMD/TACHYON/TCL paths for your machine (VMD is often a shell alias; use the real binary).
set -euo pipefail

CHAR_DIR="${1:?usage: render_cluster_centers.sh <char_dir> <out_png>}"
OUT_PNG="${2:?usage: render_cluster_centers.sh <char_dir> <out_png>}"

VMD="${VMD:-/Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64}"
TACHYON="${TACHYON:-/Applications/VMD.app/Contents/vmd2/lib/tachyon_MACOSXARM64}"
export VMDDIR="${VMDDIR:-/Applications/VMD.app/Contents/vmd2/lib}"
TCL="${TCL:-$HOME/.claude/skills/vmd-molecular-render/render_structure.tcl}"
FONT="${FONT:-/System/Library/Fonts/Supplemental/Arial.ttf}"

info="${CHAR_DIR}/centers/centers_info.csv"
[[ -f "$info" ]] || { echo "no centers_info.csv in ${CHAR_DIR}/centers/ (run characterize_clustering.py first)"; exit 1; }

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
args=(); n=0
while IFS=, read -r cid mid size rest; do
    [[ "$cid" == "cluster_id" ]] && continue
    n=$((n+1))
    pdb="${CHAR_DIR}/centers/${mid}.pdb"
    # render_structure.tcl: plain NewCartoon (no trailing resids => no highlight). </dev/null so VMD
    # doesn't eat the while-read loop's stdin.
    "$VMD" -dispdev text -e "$TCL" -args "$pdb" "$WORK/p${n}.dat" </dev/null >/dev/null 2>&1
    "$TACHYON" "$WORK/p${n}.dat" -res 900 900 -aasamples 8 -format TARGA -o "$WORK/p${n}.tga" >/dev/null 2>&1
    magick "$WORK/p${n}.tga" -trim +repage -bordercolor white -border 4% "$WORK/p${n}.png" 2>/dev/null \
        || sips -s format png "$WORK/p${n}.tga" --out "$WORK/p${n}.png" >/dev/null 2>&1
    args+=( -label "Cluster ${cid}  (n=${size})" "$WORK/p${n}.png" )
    echo "rendered panel ${n}: cluster ${cid} (n=${size})"
done < "$info"

mkdir -p "$(dirname "$OUT_PNG")"
montage -font "$FONT" -pointsize 30 -background white -fill black \
    "${args[@]}" -tile 3x2 -geometry +10+10 "$OUT_PNG"
magick "$OUT_PNG" -bordercolor white -border 2% "$OUT_PNG"
echo "wrote ${OUT_PNG}"
