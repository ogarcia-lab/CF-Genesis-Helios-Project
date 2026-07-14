#!/usr/bin/env python3
"""
cluster_redundancy.py -- run several standard clustering algorithms on ONE precomputed distance
matrix and report the redundant groups, each with a saved center (medoid = a real design).

The point is redundancy: minibinders are cheap to generate and expensive to make in the lab, so
before synthesising we collapse near-identical designs and keep one representative per group.
Running multiple algorithms at the same cutoff is a robustness check -- if DBSCAN, GROMOS,
hierarchical and k-medoids agree on a group, it is really redundant (compare_clusterings.py does
the cross-method part).

Methods (all read the precomputed matrix; all threshold-driven so none needs a preset k):
  - dbscan         density (sklearn), eps = cutoff. Singletons -> their own cluster (not "noise",
                   because a unique design is exactly what we want to keep).
  - agglomerative  average-linkage (sklearn), distance_threshold = cutoff.
  - gromos         Daura et al. greedy: repeatedly take the design with the most neighbours within
                   cutoff as a cluster center, remove it + its neighbours, repeat. Center is intrinsic.
  - kmedoids       PAM-style, k = number of clusters GROMOS found (so it is comparable at this
                   cutoff), medoids initialised from GROMOS centers.

Every method's clusters get a **medoid** = the member minimising total distance to the rest of its
cluster. That real design is the center: its id is flagged in the membership CSV and its PDB is
copied to <out_dir>/<method>/centers/ for slides.

Writes, per method, under <out_dir>/<method>/:
    membership.csv   binder_id,cluster_id,is_medoid,dist_to_medoid
    centers.csv      cluster_id,medoid_id,cluster_size,mean_intra_dist   (largest first)
    centers/<medoid_id>.pdb   (copied from --pdb_dir, if given)
and a top-level <out_dir>/<matrix_tag>_redundancy_summary.csv comparing the methods' counts.

Usage
-----
    python3 scripts/cluster_redundancy.py \\
        --matrix 07_cluster/dist_structural_tm.npy \\
        --ids    07_cluster/dist_ids.txt \\
        --cutoff 0.10 \\
        --pdb_dir 07_cluster/pdbs \\
        --out_dir 07_cluster/clustering_structural_tm
    # (cutoff is a DISTANCE: 1-TM, or RMSD Angstrom, or 1-identity -- match the matrix.)
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
import shutil
from pathlib import Path

import numpy as np

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)   # stdout, so Slurm progress lands in the .out log
log = logging.getLogger(__name__)


def gromos(dist: np.ndarray, cutoff: float) -> np.ndarray:
    """Daura greedy clustering. Returns an integer label per row."""
    n = dist.shape[0]
    neigh = dist <= cutoff
    labels = np.full(n, -1, dtype=int)
    remaining = np.ones(n, dtype=bool)
    cid = 0
    while remaining.any():
        counts = (neigh & remaining).sum(axis=1)
        counts[~remaining] = -1
        center = int(counts.argmax())
        members = np.where(neigh[center] & remaining)[0]
        if members.size == 0:
            members = np.array([center])
        labels[members] = cid
        remaining[members] = False
        cid += 1
    return labels


def kmedoids(dist: np.ndarray, k: int, init: list[int], max_iter: int = 100) -> np.ndarray:
    """PAM-style k-medoids on a precomputed distance matrix. Returns a label per row."""
    n = dist.shape[0]
    k = max(1, min(k, n))
    medoids = list(dict.fromkeys(init))[:k]
    for m in range(n):                       # pad if init had duplicates/too few
        if len(medoids) >= k:
            break
        if m not in medoids:
            medoids.append(m)
    medoids = np.array(medoids[:k])
    for _ in range(max_iter):
        labels = dist[:, medoids].argmin(axis=1)
        new = medoids.copy()
        for j in range(k):
            members = np.where(labels == j)[0]
            if members.size:
                sub = dist[np.ix_(members, members)].sum(axis=1)
                new[j] = members[int(sub.argmin())]
        if np.array_equal(np.sort(new), np.sort(medoids)):
            break
        medoids = new
    return dist[:, medoids].argmin(axis=1)


def medoid_of(dist: np.ndarray, members: np.ndarray) -> tuple[int, float]:
    """Return (global index of medoid, mean intra-cluster distance)."""
    if members.size == 1:
        return int(members[0]), 0.0
    sub = dist[np.ix_(members, members)]
    sums = sub.sum(axis=1)
    m = int(members[int(sums.argmin())])
    mean_intra = float(sub[np.triu_indices(members.size, 1)].mean())
    return m, mean_intra


def write_method(name: str, labels: np.ndarray, dist: np.ndarray, ids: list[str],
                 out_dir: Path, pdb_dir: Path | None) -> dict:
    mdir = out_dir / name
    (mdir / "centers").mkdir(parents=True, exist_ok=True)

    # relabel clusters largest-first for stable, readable ids
    uniq, counts = np.unique(labels, return_counts=True)
    order = uniq[np.argsort(-counts)]
    remap = {old: new for new, old in enumerate(order, start=1)}

    clusters = {}
    for old in order:
        members = np.where(labels == old)[0]
        med, mean_intra = medoid_of(dist, members)
        clusters[remap[old]] = {"members": members, "medoid": med, "mean_intra": mean_intra}

    with open(mdir / "membership.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "cluster_id", "is_medoid", "dist_to_medoid"])
        for cid, c in sorted(clusters.items()):
            med = c["medoid"]
            for m in c["members"]:
                w.writerow([ids[m], cid, int(m == med), f"{dist[m, med]:.4f}"])

    with open(mdir / "centers.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cluster_id", "medoid_id", "cluster_size", "mean_intra_dist"])
        for cid, c in sorted(clusters.items()):
            w.writerow([cid, ids[c["medoid"]], c["members"].size, f"{c['mean_intra']:.4f}"])
            if pdb_dir:
                src = pdb_dir / f"{ids[c['medoid']]}.pdb"
                if src.exists():
                    shutil.copy2(src, mdir / "centers" / src.name)

    sizes = np.array([c["members"].size for c in clusters.values()])
    n_singleton = int((sizes == 1).sum())
    log.info("  %-13s %5d clusters  (%d singletons, largest %d)  -> %s",
             name, len(clusters), n_singleton, int(sizes.max()), mdir)
    return {"method": name, "n_clusters": len(clusters), "n_singletons": n_singleton,
            "largest": int(sizes.max()), "n_input": len(ids)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", required=True, type=Path, help="precomputed NxN distance .npy")
    ap.add_argument("--ids", required=True, type=Path, help="row order for the matrix, one id/line")
    ap.add_argument("--cutoff", required=True, type=float,
                    help="redundancy DISTANCE cutoff (match the matrix: 1-TM, RMSD A, or 1-identity)")
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--pdb_dir", type=Path, help="copy each medoid's PDB here for slides (optional)")
    ap.add_argument("--methods", default="dbscan,agglomerative,gromos,kmedoids")
    args = ap.parse_args()

    dist = np.load(args.matrix)
    ids = [ln.strip() for ln in open(args.ids) if ln.strip()]
    if dist.shape != (len(ids), len(ids)):
        raise SystemExit(f"matrix {dist.shape} != {len(ids)} ids")
    dist = np.asarray(dist, dtype=np.float64)
    dist = np.maximum(dist, dist.T)          # enforce symmetry
    np.fill_diagonal(dist, 0.0)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    want = [m.strip() for m in args.methods.split(",") if m.strip()]
    tag = args.matrix.stem
    log.info("clustering %d binders at cutoff %.4f  (matrix %s)", len(ids), args.cutoff, tag)

    label_sets: dict[str, np.ndarray] = {}
    if "gromos" in want or "kmedoids" in want:
        g = gromos(dist, args.cutoff)
        label_sets["gromos"] = g
    if "dbscan" in want:
        from sklearn.cluster import DBSCAN
        lab = DBSCAN(eps=args.cutoff, min_samples=2, metric="precomputed").fit_predict(dist)
        # DBSCAN marks singletons as -1 ("noise"); a unique design is a keeper, so give each its own id.
        nxt = (lab.max() + 1) if (lab >= 0).any() else 0
        for i in np.where(lab == -1)[0]:
            lab[i] = nxt
            nxt += 1
        label_sets["dbscan"] = lab
    if "agglomerative" in want:
        from sklearn.cluster import AgglomerativeClustering
        lab = AgglomerativeClustering(n_clusters=None, distance_threshold=args.cutoff,
                                      metric="precomputed", linkage="average").fit_predict(dist)
        label_sets["agglomerative"] = lab
    if "kmedoids" in want:
        k = len(np.unique(label_sets["gromos"]))
        centers_init = []
        for c in np.unique(label_sets["gromos"]):
            members = np.where(label_sets["gromos"] == c)[0]
            centers_init.append(medoid_of(dist, members)[0])
        label_sets["kmedoids"] = kmedoids(dist, k, centers_init)

    summary = [write_method(name, label_sets[name], dist, ids, args.out_dir, args.pdb_dir)
               for name in want if name in label_sets]

    sfile = args.out_dir / f"{tag}_redundancy_summary.csv"
    with open(sfile, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["method", "n_input", "n_clusters", "n_singletons", "largest"])
        w.writeheader()
        w.writerows(summary)
    log.info("summary -> %s", sfile)
    for s in summary:
        red = s["n_input"] - s["n_clusters"]
        log.info("  %-13s keeps %d of %d designs  (%d redundant, %.1f%%)",
                 s["method"], s["n_clusters"], s["n_input"], red, 100 * red / max(s["n_input"], 1))


if __name__ == "__main__":
    main()
