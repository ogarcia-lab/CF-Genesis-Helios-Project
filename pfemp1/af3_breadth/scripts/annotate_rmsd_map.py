#!/usr/bin/env python3
"""
annotate_rmsd_map.py -- box + label the clusters on the RMSD design-space map, and pull out the
structures they correspond to (plus one genuinely distant design for contrast).

Produces a figure where each of the top-N RMSD clusters is boxed and labelled (C1, C2, ...), so the
map can be shown next to renders of those cluster centers -- "here is a knot on the map, and here is
what that knot's design actually looks like". Also picks one **outlier**: the design with the largest
mean RMSD to all the cluster centers (chosen from the REAL distance matrix, not the lossy 2-D
projection), marked on the map as a contrast structure.

Outputs into <out_dir>:
    embedding_rmsd_annotated.png   the map with labelled boxes + the outlier marked
    structures/<label>_<binder_id>.pdb   medoid of each boxed cluster + the outlier
    structures/labels.csv          label,binder_id,cluster_size,role,mds_x,mds_y

Then render structures/*.pdb locally (see scripts/render_cluster_centers.sh) and montage them in
label order next to the map.

Usage
-----
    python3 scripts/annotate_rmsd_map.py --cluster_dir 07_cluster \\
        --out_dir 07_cluster/characterization/rmsd_annotated --top_clusters 5
"""

from __future__ import annotations

import argparse
import csv
import logging
import shutil
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from characterize_clustering import classical_mds, read_membership   # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cluster_dir", required=True, type=Path)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--method", default="gromos", help="which clustering to box (default gromos)")
    ap.add_argument("--top_clusters", type=int, default=5)
    args = ap.parse_args()

    cd = args.cluster_dir
    ids = [ln.strip() for ln in open(cd / "dist_ids.txt") if ln.strip()]
    idx = {b: i for i, b in enumerate(ids)}
    D = np.asarray(np.load(cd / "dist_structural_rmsd.npy"), dtype=np.float64)
    D = np.maximum(D, D.T); np.fill_diagonal(D, 0.0)

    memb = read_membership(cd / f"clustering_structural_rmsd" / args.method / "membership.csv")
    labels = np.array([memb.get(b, -1) for b in ids])

    # medoid of each cluster, from centers.csv (written by cluster_redundancy.py)
    centers = {}
    with open(cd / "clustering_structural_rmsd" / args.method / "centers.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            centers[int(r["cluster_id"])] = (r["medoid_id"], int(r["cluster_size"]))

    top = [c for c, (_m, s) in sorted(centers.items(), key=lambda kv: -kv[1][1]) if s > 1][:args.top_clusters]
    log.info("boxing top %d RMSD clusters (sizes %s)", len(top), [centers[c][1] for c in top])

    log.info("computing MDS coords (n=%d) ...", len(ids))
    xy, frac = classical_mds(D, 2, return_frac=True)
    log.info("top-2 MDS axes carry %.1f%% of the distance structure "
             "(this is why we cluster on the RAW matrix, not on these coords)", 100 * frac)

    # --- outlier: max MEAN TRUE RMSD to the cluster medoids (not an MDS-space pick) -----------
    med_idx = [idx[centers[c][0]] for c in top]
    mean_to_meds = D[:, med_idx].mean(axis=1)
    in_a_box = np.isin(labels, top)
    mean_to_meds_masked = np.where(in_a_box, -np.inf, mean_to_meds)
    out_i = int(mean_to_meds_masked.argmax())
    log.info("outlier: %s  (mean RMSD to the %d cluster centers = %.2f A)",
             ids[out_i], len(top), mean_to_meds[out_i])

    # --- figure: (A) full map for context, (B) zoom on the cluster corner --------------------
    # The clusters sit in a small region of the projection, so boxes collide on the full map;
    # panel B zooms that region. NB overlap is partly the 2-D projection's fault -- these groups
    # ARE distinct in true RMSD, but MDS squashes them together.
    cmap = plt.get_cmap("tab10")
    rows = []
    cluster_pts = np.vstack([xy[labels == c] for c in top])
    # np.ptp(a), not a.ptp(): the ndarray method was removed in NumPy 2.0 (the cluster env has 2.x)
    zpad = 0.12 * max(np.ptp(cluster_pts[:, 0]), np.ptp(cluster_pts[:, 1]))
    zx0, zx1 = cluster_pts[:, 0].min() - zpad, cluster_pts[:, 0].max() + zpad
    zy0, zy1 = cluster_pts[:, 1].min() - zpad, cluster_pts[:, 1].max() + zpad

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.6, 6.6))
    for ax in (axA, axB):
        ax.scatter(xy[:, 0], xy[:, 1], s=6, c="#D5D5D5", alpha=0.6, linewidths=0,
                   label="other designs" if ax is axA else None)

    box_pad = 0.02 * max(np.ptp(xy[:, 0]), np.ptp(xy[:, 1]))
    for k, c in enumerate(top):
        pts = xy[labels == c]
        col = cmap(k % 10)
        for ax in (axA, axB):
            ax.scatter(pts[:, 0], pts[:, 1], s=30, color=col, edgecolors="k", linewidths=0.3, zorder=3)
        x0, y0 = pts[:, 0].min() - box_pad, pts[:, 1].min() - box_pad
        w, h = np.ptp(pts[:, 0]) + 2 * box_pad, np.ptp(pts[:, 1]) + 2 * box_pad
        for ax in (axA, axB):
            ax.add_patch(Rectangle((x0, y0), w, h, fill=False, ec=col, lw=1.8, zorder=4))
        # stagger labels (alternate above/below) so they don't collide in the crowded corner
        above = (k % 2 == 0)
        axB.annotate(f"C{k+1} (n={centers[c][1]})",
                     (x0 + w / 2, y0 + h if above else y0), ha="center",
                     va="bottom" if above else "top",
                     xytext=(0, 5 if above else -5), textcoords="offset points",
                     fontsize=11, fontweight="bold", color=col, zorder=5)
        mi = idx[centers[c][0]]
        rows.append({"label": f"C{k+1}", "binder_id": centers[c][0], "cluster_size": centers[c][1],
                     "role": "cluster_medoid", "mds_x": round(float(xy[mi, 0]), 4),
                     "mds_y": round(float(xy[mi, 1]), 4)})

    # outlier: only on the full map (it is far outside the zoom)
    axA.scatter(xy[out_i, 0], xy[out_i, 1], s=200, marker="*", color="black", zorder=6)
    axA.annotate(f"OUT\n(mean {mean_to_meds[out_i]:.1f} $\\AA$ from every center)",
                 (xy[out_i, 0], xy[out_i, 1]), ha="center", va="top",
                 fontsize=9.5, fontweight="bold", xytext=(0, -14), textcoords="offset points", zorder=6)
    rows.append({"label": "OUT", "binder_id": ids[out_i], "cluster_size": 1, "role": "outlier",
                 "mds_x": round(float(xy[out_i, 0]), 4), "mds_y": round(float(xy[out_i, 1]), 4)})

    # mark the zoom region on panel A
    axA.add_patch(Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0, fill=False, ec="0.35",
                            lw=1.2, ls="--", zorder=5))
    axA.annotate("B", (zx1, zy1), ha="left", va="bottom", fontsize=13, fontweight="bold", color="0.35")

    axA.set_title("A.  Whole RMSD design space (top-2 axes carry %.0f%% of the distance structure)\n"
                  "(the boxed groups sit in one small region; OUT is far away)" % (100 * frac),
                  fontsize=11)
    axB.set_xlim(zx0, zx1); axB.set_ylim(zy0, zy1)
    axB.set_title("B.  Zoom: near-identical-backbone clusters C1-C%d ($\\leq$0.5 $\\AA$)\n"
                  "(boxes overlap from the 2-D projection, not because the groups merge)"
                  % len(top), fontsize=11)
    for ax in (axA, axB):
        ax.set_xlabel("MDS axis 1"); ax.set_ylabel("MDS axis 2")
    axA.legend(fontsize=8, loc="best")
    fig.tight_layout()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out_dir / "embedding_rmsd_annotated.png", dpi=150)
    plt.close(fig)

    # --- export the structures ----------------------------------------------------------------
    sdir = args.out_dir / "structures"; sdir.mkdir(parents=True, exist_ok=True)
    for r in rows:
        src = cd / "pdbs" / f"{r['binder_id']}.pdb"
        if src.exists():
            shutil.copy2(src, sdir / f"{r['label']}_{r['binder_id']}.pdb")
        else:
            log.warning("missing PDB for %s (%s)", r["label"], r["binder_id"])
    with open(sdir / "labels.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["label", "binder_id", "cluster_size", "role", "mds_x", "mds_y"])
        w.writeheader(); w.writerows(rows)

    log.info("wrote %s and %d structures -> %s",
             args.out_dir / "embedding_rmsd_annotated.png", len(rows), sdir)


if __name__ == "__main__":
    main()
