#!/usr/bin/env python3
"""
compare_clusterings.py -- do the methods agree, and what is the non-redundant set to synthesise?

Reads several `<method>/membership.csv` files (from cluster_redundancy.py, across BOTH the
structural and sequence matrices) and produces:

  1. agreement.csv        pairwise Adjusted Rand Index + Adjusted Mutual Information between every
                          pair of partitions. High ARI = the methods (or the struct vs seq views)
                          see the same redundancy; low ARI = the grouping is method-dependent and
                          the cutoff/metric needs a second look.

  2. consensus_membership.csv   a consensus partition built from the co-association matrix: two
                          designs are consensus-redundant if a fraction >= --consensus of the input
                          partitions place them together. Connected components of that graph are the
                          consensus clusters. This is the defensible "these really are duplicates".

  3. nonredundant_representatives.csv   ONE design per consensus cluster -- the deliverable: the set
                          worth making experimentally. Representative = the consensus medoid if a
                          distance matrix is supplied, else the design most-often a medoid across
                          the input methods. Joined to sequence (from --binders) and, if given, the
                          extracted_index.csv provenance (which fold it came from, binder pLDDT).

Usage
-----
    python3 scripts/compare_clusterings.py \\
        --memberships 07_cluster/clustering_structural_tm/{dbscan,agglomerative,gromos,kmedoids}/membership.csv \\
                      07_cluster/clustering_sequence/{dbscan,agglomerative,gromos,kmedoids}/membership.csv \\
        --labels struct_dbscan struct_agg struct_gromos struct_kmed seq_dbscan seq_agg seq_gromos seq_kmed \\
        --out_prefix 07_cluster/consensus \\
        --consensus 0.5 \\
        --binders inputs/binders.csv --index 07_cluster/extracted_index.csv \\
        --rep_matrix 07_cluster/dist_structural_tm.npy --rep_ids 07_cluster/dist_ids.txt
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path

import numpy as np

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)   # stdout, so Slurm progress lands in the .out log
log = logging.getLogger(__name__)


def read_membership(path: Path) -> dict[str, int]:
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            out[row["binder_id"]] = int(row["cluster_id"])
    return out


def read_medoids(path: Path) -> set[str]:
    out = set()
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("is_medoid") == "1":
                out.add(row["binder_id"])
    return out


def connected_components(n: int, adj: dict[int, set[int]]) -> np.ndarray:
    labels = np.full(n, -1, dtype=int)
    cid = 0
    for s in range(n):
        if labels[s] != -1:
            continue
        stack, labels[s] = [s], cid
        while stack:
            u = stack.pop()
            for v in adj.get(u, ()):  # neighbours
                if labels[v] == -1:
                    labels[v] = cid
                    stack.append(v)
        cid += 1
    return labels


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--memberships", nargs="+", required=True, type=Path)
    ap.add_argument("--labels", nargs="+", required=True, help="short name per membership file")
    ap.add_argument("--out_prefix", required=True, type=Path)
    ap.add_argument("--consensus", type=float, default=0.5,
                    help="fraction of partitions that must co-group two designs (default 0.5)")
    ap.add_argument("--binders", type=Path, help="binders.csv, to attach sequences to reps")
    ap.add_argument("--index", type=Path, help="extracted_index.csv, to attach fold provenance/pLDDT")
    ap.add_argument("--rep_matrix", type=Path, help="distance .npy to pick each consensus medoid")
    ap.add_argument("--rep_ids", type=Path, help="id order for --rep_matrix")
    args = ap.parse_args()

    if len(args.memberships) != len(args.labels):
        raise SystemExit("need one --labels entry per --memberships file")
    parts = [read_membership(p) for p in args.memberships]
    medoid_sets = [read_medoids(p) for p in args.memberships]

    # common id universe (intersection -- every partition must label every design it votes on)
    ids = sorted(set.intersection(*[set(p) for p in parts]))
    idx = {i: k for k, i in enumerate(ids)}
    n = len(ids)
    log.info("%d partitions over %d shared binders", len(parts), n)
    label_arrays = [np.array([p[i] for i in ids]) for p in parts]

    # 1. pairwise agreement
    from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score
    ag = Path(f"{args.out_prefix}_agreement.csv")
    with open(ag, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["a", "b", "ARI", "AMI"])
        for i in range(len(parts)):
            for j in range(i + 1, len(parts)):
                w.writerow([args.labels[i], args.labels[j],
                            f"{adjusted_rand_score(label_arrays[i], label_arrays[j]):.4f}",
                            f"{adjusted_mutual_info_score(label_arrays[i], label_arrays[j]):.4f}"])
    log.info("agreement -> %s", ag)

    # 2. co-association -> consensus. Count, per pair, how many partitions co-group them.
    m = len(parts)
    need = args.consensus * m
    coassoc = np.zeros((n, n), dtype=np.int16)
    for lab in label_arrays:
        for c in np.unique(lab):
            members = np.where(lab == c)[0]
            if members.size > 1:
                mm = members[:, None]
                coassoc[mm, members] += 1
    adj: dict[int, set[int]] = {}
    iu, ju = np.where(np.triu(coassoc, 1) >= need)
    for a, b in zip(iu.tolist(), ju.tolist()):
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    consensus = connected_components(n, adj)

    uniq, counts = np.unique(consensus, return_counts=True)
    order = uniq[np.argsort(-counts)]
    remap = {old: new for new, old in enumerate(order, start=1)}
    n_red = n - len(uniq)
    log.info("consensus (>= %.0f%% of methods): %d groups from %d designs -> %d redundant (%.1f%%)",
             100 * args.consensus, len(uniq), n, n_red, 100 * n_red / max(n, 1))

    # medoid picker for consensus clusters
    rep_dist = rep_idx = None
    if args.rep_matrix and args.rep_ids:
        rep_dist = np.load(args.rep_matrix)
        rep_ids = [ln.strip() for ln in open(args.rep_ids) if ln.strip()]
        rep_idx = {i: k for k, i in enumerate(rep_ids)}

    def pick_rep(members: list[int]) -> str:
        member_ids = [ids[x] for x in members]
        if len(member_ids) == 1:
            return member_ids[0]
        if rep_dist is not None and all(i in rep_idx for i in member_ids):
            gi = [rep_idx[i] for i in member_ids]
            sub = rep_dist[np.ix_(gi, gi)]
            return member_ids[int(sub.sum(axis=1).argmin())]
        # fallback: most often a medoid across the input methods
        votes = {i: sum(i in ms for ms in medoid_sets) for i in member_ids}
        return max(member_ids, key=lambda i: (votes[i], i))

    seqs = {}
    if args.binders:
        with open(args.binders, newline="") as fh:
            for row in csv.DictReader(fh):
                bid = row.get("binder_id") or row.get("id") or row.get("name")
                seqs[bid] = row.get("sequence", "")
    prov = {}
    if args.index:
        with open(args.index, newline="") as fh:
            for row in csv.DictReader(fh):
                prov[row["binder_id"]] = row

    memb_csv = Path(f"{args.out_prefix}_membership.csv")
    with open(memb_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "consensus_cluster", "cluster_size"])
        for old in order:
            members = np.where(consensus == old)[0]
            for x in members:
                w.writerow([ids[x], remap[old], members.size])

    reps_csv = Path(f"{args.out_prefix}_nonredundant_representatives.csv")
    with open(reps_csv, "w", newline="") as fh:
        cols = ["consensus_cluster", "representative_id", "cluster_size", "binder_plddt",
                "source_variant", "sequence"]
        w = csv.writer(fh)
        w.writerow(cols)
        for old in order:
            members = np.where(consensus == old)[0].tolist()
            rep = pick_rep(members)
            p = prov.get(rep, {})
            w.writerow([remap[old], rep, len(members), p.get("binder_plddt", ""),
                        p.get("variant_id", ""), seqs.get(rep, "")])
    log.info("consensus membership -> %s", memb_csv)
    log.info("NON-REDUNDANT SET (%d designs to synthesise) -> %s", len(uniq), reps_csv)


if __name__ == "__main__":
    main()
