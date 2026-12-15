#!/usr/bin/env bash
# Render front and side Tachyon PNGs (and optional 1x2 montage) for one AF3 complex.
# Usage: bash pfemp1/af3_callouts38_8vdl/viz/render_one_complex.sh [DP4_15527]

set -euo pipefail

DESIGN="${1:-DP4_15527}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RUN_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPO_DIR="$(cd "${RUN_DIR}/../.." && pwd)"
OUT_DIR="${REPO_DIR}/_inbox/callouts38_8vdl_vmd"

export VMDDIR="/Applications/VMD.app/Contents/vmd2/lib"
export STRIDE_BIN="${VMDDIR}/stride_MACOSXARM64"
export SURF_BIN="${VMDDIR}/surf_MACOSXARM64"
VMD="${VMDDIR}/vmd_MACOSXARM64"
TACHYON="${VMDDIR}/tachyon_MACOSXARM64"

if [[ ! -x "${VMD}" || ! -x "${TACHYON}" ]]; then
    echo "Missing VMD or Tachyon binary under ${VMDDIR}"
    exit 1
fi

python3 "${RUN_DIR}/scripts/prep_vmd_complex.py" --design "${DESIGN}" --out_dir "${OUT_DIR}"

PDB_PATH="${OUT_DIR}/${DESIGN}_aligned8vdl.pdb"
PREFIX="${OUT_DIR}/${DESIGN}"

"${VMD}" -dispdev text -e "${SCRIPT_DIR}/render_complex.tcl" -args "${PDB_PATH}" "${PREFIX}"

for VIEW in front side; do
    "${TACHYON}" "${PREFIX}_${VIEW}.dat" -res 2400 2400 -aasamples 12 -format TARGA -o "${PREFIX}_${VIEW}.tga"
    sips -s format png "${PREFIX}_${VIEW}.tga" --out "${PREFIX}_${VIEW}.png" >/dev/null
    if command -v magick >/dev/null 2>&1; then
        magick "${PREFIX}_${VIEW}.png" -trim +repage -bordercolor white -border 5% "${PREFIX}_${VIEW}.png"
    fi
    rm -f "${PREFIX}_${VIEW}.tga" "${PREFIX}_${VIEW}.dat"
done

if command -v montage >/dev/null 2>&1; then
    FONT="/System/Library/Fonts/Supplemental/Arial.ttf"
    montage -font "${FONT}" -pointsize 30 -background white -fill black \
        -label "${DESIGN} front view" "${PREFIX}_front.png" \
        -label "${DESIGN} side view" "${PREFIX}_side.png" \
        -tile 2x1 -geometry +12+12 "${PREFIX}_panel.png"
    echo "Wrote ${PREFIX}_panel.png"
else
    echo "Wrote ${PREFIX}_front.png and ${PREFIX}_side.png"
fi
