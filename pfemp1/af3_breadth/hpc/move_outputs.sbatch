#!/usr/bin/env bash
#SBATCH -p data-mover              # Slurm data-mover node (gemini-data2); no QOS limits, 14d max
#SBATCH -J af3_move
#SBATCH -t 2-00:00:00              # generous: ~220k prediction dirs = millions of small files
#SBATCH -c 4
#SBATCH --mem=8gb
#SBATCH -o move_af3_%j.out
#
# Relocate the AF3 breadth-screen predictions to Altin-lab storage on Gemini.
# Runs on the Slurm data mover via the `data-mover` partition -- the right place for
# bulk copies (keeps the login/compute nodes free; built for long transfers).
#
# Usage:
#   sbatch hpc/move_outputs.sbatch <SRC_DIR> <DEST_PARENT>
#
# e.g.
#   sbatch hpc/move_outputs.sbatch \
#       /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3 \
#       /tgen_labs/altin/<lab-subpath>/minibinder_af3_breadth
#
# SRC_DIR      the directory to move (recommend the whole 05_af3/ -- it holds both
#              outputs/ AND inputs_manifest.csv, which extract_iptm.py needs later).
# DEST_PARENT  where it lands; SRC's basename is recreated under it (so the example
#              above produces .../minibinder_af3_breadth/05_af3/...).
#
# SAFETY: this COPIES and verifies; it does NOT delete the source. When the log shows
# matching file counts and a clean verify pass, remove the source with the command the
# job prints at the end. Re-running is safe -- rsync skips already-copied files, so if
# the job hits the walltime just resubmit the same line.
set -euo pipefail

SRC="${1:?usage: sbatch move_outputs.sbatch <SRC_DIR> <DEST_PARENT>}"
DEST="${2:?usage: sbatch move_outputs.sbatch <SRC_DIR> <DEST_PARENT>}"
SRC="${SRC%/}"; DEST="${DEST%/}"     # strip trailing slashes so basename is recreated under DEST

echo "==== af3 move  host=$(hostname)  start=$(date) ===="
echo "SRC =$SRC"
echo "DEST=$DEST"
[[ -d "$SRC" ]] || { echo "ERROR: source dir not found: $SRC"; exit 1; }
mkdir -p "$DEST"

echo ">> source footprint (this can take a minute over many small files)"
du -sh "$SRC" || true
src_n=$(find "$SRC" -type f | wc -l)
echo "source files: ${src_n}"

# -a archive (perms/times/symlinks), -H preserve hardlinks, --partial resume interrupted
# files, --info progress+stats. No --delete (never toward /tgen_labs). Trailing slash on
# neither operand => SRC recreated as a subdir of DEST.
echo ">> rsync copy  ($(date))"
rsync -aH --partial --info=progress2,stats2 "$SRC" "$DEST/"

base=$(basename "$SRC")
echo ">> verify: files still pending transfer (should be 0)"
pending=$(rsync -aH --dry-run --itemize-changes "$SRC" "$DEST/" | grep -c '^<f' || true)
echo "pending file transfers after copy: ${pending}"

echo ">> destination footprint"
du -sh "$DEST/$base" || true
dst_n=$(find "$DEST/$base" -type f | wc -l)
echo "dest files: ${dst_n}   (source had ${src_n})"

echo
if [[ "${pending}" -eq 0 && "${dst_n}" -eq "${src_n}" ]]; then
    echo "VERIFY CLEAN: all ${src_n} files present at dest, nothing pending."
    echo "Source NOT deleted. To reclaim the source space, run:"
    echo "    rm -rf '${SRC}'"
else
    echo "VERIFY MISMATCH: pending=${pending}, dest=${dst_n} vs source=${src_n}."
    echo "DO NOT delete the source. Re-run this job to fill gaps, then re-check."
fi
echo "==== end=$(date) ===="
