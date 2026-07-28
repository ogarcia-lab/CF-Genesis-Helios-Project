#!/usr/bin/env python3
"""
Greedy (GROMOS-style) clustering + silhouette score, run on the real
precomputed distance matrices (not the 2-D MDS map).

Algorithm (matches the walkthrough doc's description of GROMOS):
    while unassigned points remain:
        pick the unassigned point with the most unassigned neighbors
        (neighbor = distance <= cutoff)
        that point + its neighbors become a cluster
        remove them, repeat

Run for both views: structural (RMSD) and sequence.
"""

import argparse
import numpy as np
import pandas as pd
from sklearn.metrics import silhouette_score, silhouette_samples

# Defaults from the walkthrough doc's "current defaults" (dashed lines in the
# threshold-sweep plot): RMSD near-identical-backbone = 0.5 Angstrom,
# sequence near-identical = 0.10 (i.e. >=90% identity).
DEFAULT_CUTOFFS = {"structural_rmsd": 0.5, "sequence": 0.10}


def greedy_cluster(D: np.ndarray, cutoff: float) -> np.ndarray:
    """GROMOS-style greedy clustering on a precomputed distance matrix."""
    n = D.shape[0]
    neighbor_mask = D <= cutoff                     # n x n boolean
    counts = neighbor_mask.sum(axis=1).astype(int)  # neighbor count per point
    assigned = np.zeros(n, dtype=bool)
    labels = np.full(n, -1, dtype=int)

    cluster_id = 0
    n_remaining = n
    while n_remaining > 0:
        counts_visible = np.where(assigned, -1, counts)
        seed = counts_visible.argmax()
        members = np.where(neighbor_mask[seed] & ~assigned)[0]

        labels[members] = cluster_id
        assigned[members] = True
        n_remaining -= len(members)
        cluster_id += 1

        if n_remaining > 0:
            # a point's neighbor count drops by however many of the newly
            # assigned members it was neighbors with
            counts -= neighbor_mask[:, members].sum(axis=1)

    return labels


def run_view(cluster_dir: str, ids: list[str], view: str, cutoff: float, out_tsv: str):
    D = np.load(f"{cluster_dir}/dist_{view}.npy")
    labels = greedy_cluster(D, cutoff)

    score = silhouette_score(D, labels, metric="precomputed")
    per_design = silhouette_samples(D, labels, metric="precomputed")
    n_clusters = len(set(labels))
    sizes = pd.Series(labels).value_counts()
    print(f"[{view}] cutoff={cutoff}  {len(ids)} designs -> {n_clusters} clusters  "
          f"({(sizes == 1).sum()} singletons)  mean silhouette = {score:.4f}")

    pd.DataFrame({
        "binder_id": ids,
        "cluster": labels,
        "cluster_size": sizes.loc[labels].to_numpy(),
        "silhouette": per_design,
    }).to_csv(out_tsv, sep="\t", index=False)
    print(f"  per-design results written to {out_tsv}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cluster_dir", default="07_cluster")
    ap.add_argument("--rmsd-cutoff", type=float, default=DEFAULT_CUTOFFS["structural_rmsd"])
    ap.add_argument("--seq-cutoff", type=float, default=DEFAULT_CUTOFFS["sequence"])
    args = ap.parse_args()

    ids = open(f"{args.cluster_dir}/dist_ids.txt").read().split()

    run_view(args.cluster_dir, ids, "structural_rmsd", args.rmsd_cutoff,
              f"{args.cluster_dir}/greedy_structural_rmsd_silhouette.tsv")
    run_view(args.cluster_dir, ids, "sequence", args.seq_cutoff,
              f"{args.cluster_dir}/greedy_sequence_silhouette.tsv")


if __name__ == "__main__":
    main()