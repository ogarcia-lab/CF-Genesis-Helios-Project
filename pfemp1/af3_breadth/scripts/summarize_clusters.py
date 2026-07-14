#!/usr/bin/env python3
"""
summarize_clusters.py -- turn foldseek's cluster TSV into the tables we actually reason about.

foldseek easy-cluster writes `<prefix>_cluster.tsv`: two columns, no header, one row per
member --

    <representative>\t<member>

...where each id is the input filename stem (our binder_id) possibly with a chain suffix that
foldseek appends (e.g. `<binder>.pdb_A`). We strip both.

Writes
------
    <out_prefix>_membership.csv   binder_id,cluster_rep,cluster_id,cluster_size
    <out_prefix>_sizes.csv        cluster_id,cluster_rep,cluster_size   (largest first)

and prints the numbers that matter for the DP4 selection question: how many structural
clusters do the designs actually collapse into, and how top-heavy is the distribution.

Usage
-----
    python3 scripts/summarize_clusters.py \\
        --cluster_tsv 07_cluster/foldseek/binders_cluster.tsv \\
        --out_prefix  07_cluster/clusters
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from collections import defaultdict
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)   # stdout, so Slurm progress lands in the .out log
log = logging.getLogger(__name__)


def clean(x: str) -> str:
    """`abc123.pdb_A` / `abc123.pdb` / `abc123` -> `abc123`."""
    for suf in (".pdb", ".cif"):
        i = x.find(suf)
        if i != -1:
            return x[:i]
    return x


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cluster_tsv", required=True, type=Path,
                    help="foldseek easy-cluster output: <prefix>_cluster.tsv")
    ap.add_argument("--out_prefix", required=True, type=Path)
    args = ap.parse_args()

    members: dict[str, list[str]] = defaultdict(list)
    with open(args.cluster_tsv) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            rep, mem = clean(parts[0]), clean(parts[1])
            members[rep].append(mem)

    # largest cluster first; ties broken by rep id so the numbering is reproducible
    order = sorted(members, key=lambda r: (-len(members[r]), r))
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    sizes_csv = Path(f"{args.out_prefix}_sizes.csv")
    memb_csv = Path(f"{args.out_prefix}_membership.csv")

    with open(sizes_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cluster_id", "cluster_rep", "cluster_size"])
        for cid, rep in enumerate(order, start=1):
            w.writerow([cid, rep, len(members[rep])])

    with open(memb_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "cluster_rep", "cluster_id", "cluster_size"])
        for cid, rep in enumerate(order, start=1):
            for mem in sorted(members[rep]):
                w.writerow([mem, rep, cid, len(members[rep])])

    n_mem = sum(len(v) for v in members.values())
    n_cl = len(members)
    sizes = [len(members[r]) for r in order]
    singletons = sum(1 for s in sizes if s == 1)
    top10 = sum(sizes[:10])

    log.info("members (binders) clustered : %d", n_mem)
    log.info("clusters                    : %d  (%.1f%% of the input)", n_cl, 100 * n_cl / max(n_mem, 1))
    log.info("singletons                  : %d  (%.1f%% of clusters)", singletons,
             100 * singletons / max(n_cl, 1))
    log.info("largest cluster             : %d members", sizes[0] if sizes else 0)
    log.info("top 10 clusters hold        : %d members (%.1f%% of all binders)",
             top10, 100 * top10 / max(n_mem, 1))
    log.info("-> %s", sizes_csv)
    log.info("-> %s", memb_csv)


if __name__ == "__main__":
    main()
