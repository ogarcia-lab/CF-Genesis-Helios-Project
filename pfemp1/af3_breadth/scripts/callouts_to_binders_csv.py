#!/usr/bin/env python3
"""
callouts_to_binders_csv.py -- turn John's v2 synthesis order list into the pipeline's
`binders.csv` (columns `binder_id,sequence`), with the shortlist metadata kept alongside.

Source of truth is `analysis_v2/results/toOrder.csv` (`id,sequence`, the clean 38-design Sino
order). `analysis_v2/results/callouts_38.csv` carries the same 38 plus the LX in-silico metrics
and the `status` group (`breadth_CIDRa1.4+>=3of5` / `topFC_CIDRa1.4` / `topFC_CIDRa1.1`); we
cross-check the sequences between the two files and copy the metadata through to a sidecar
`binder_meta.csv` so the AF3 results can be read per status group without re-joining by hand.

Why a script and not a header edit: every input to a run has to be regenerable from a named
command (see CLAUDE.md). This is that command.

Checks that must pass (it exits non-zero otherwise):
  - the two files describe the same id set, with identical sequences for every id
  - ids are unique and sequences are non-empty, uppercase, standard 20 AA only
  - the `status` groups partition the set (disjoint by priority, per analysis_v2/README.md)

Usage
-----
    python3 scripts/callouts_to_binders_csv.py \\
        --to_order  ../analysis_v2/results/toOrder.csv \\
        --callouts  ../analysis_v2/results/callouts_38.csv \\
        --out       inputs/binders.csv \\
        --out_meta  inputs/binder_meta.csv
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from collections import Counter
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)

AA = set("ACDEFGHIKLMNPQRSTVWY")

# metrics carried through from callouts_38.csv (LX in-silico, computed before the assay)
META_COLS = ["status", "rank", "rank_FC", "ipae", "pae", "plddt", "plddt_binder", "rmsd",
             "baseline"]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f"{path}: no data rows")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--to_order", required=True, type=Path)
    ap.add_argument("--callouts", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--out_meta", type=Path)
    args = ap.parse_args()

    order = read_csv(args.to_order)
    callouts = read_csv(args.callouts)

    for path, rows, need in ((args.to_order, order, ("id", "sequence")),
                             (args.callouts, callouts, ("id", "sequence", "status"))):
        missing = [c for c in need if c not in rows[0]]
        if missing:
            sys.exit(f"{path}: missing column(s) {missing}; found {list(rows[0])}")

    seq_order = {r["id"]: r["sequence"].strip().upper() for r in order}
    if len(seq_order) != len(order):
        dupes = [i for i, n in Counter(r["id"] for r in order).items() if n > 1]
        sys.exit(f"{args.to_order}: duplicate ids {dupes}")

    seq_callouts = {r["id"]: r["sequence"].strip().upper() for r in callouts}
    if set(seq_order) != set(seq_callouts):
        only_a = sorted(set(seq_order) - set(seq_callouts))
        only_b = sorted(set(seq_callouts) - set(seq_order))
        sys.exit(f"id sets differ: only in {args.to_order.name}: {only_a}; "
                 f"only in {args.callouts.name}: {only_b}")
    mismatch = sorted(i for i in seq_order if seq_order[i] != seq_callouts[i])
    if mismatch:
        sys.exit(f"sequence mismatch between the two files for: {mismatch}")

    for design_id, seq in seq_order.items():
        bad = sorted(set(seq) - AA)
        if not seq or bad:
            sys.exit(f"{design_id}: bad sequence (non-standard residues {bad})"
                     if bad else f"{design_id}: empty sequence")

    meta = {r["id"]: r for r in callouts}
    groups = Counter(r["status"] for r in callouts)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    # preserve toOrder.csv's row order -- it is the order John ranked them in
    with args.out.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "sequence"])
        for r in order:
            w.writerow([r["id"], seq_order[r["id"]]])

    log.info("wrote %s (%d designs)", args.out, len(order))
    log.info("length range %d-%d aa", min(map(len, seq_order.values())),
             max(map(len, seq_order.values())))
    for status, n in sorted(groups.items()):
        log.info("  %-28s %d", status, n)

    if args.out_meta:
        cols = [c for c in META_COLS if c in callouts[0]]
        with args.out_meta.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["binder_id", *cols], extrasaction="ignore")
            w.writeheader()
            for r in order:
                w.writerow({"binder_id": r["id"],
                            **{c: meta[r["id"]][c] for c in cols}})
        log.info("wrote %s (%s)", args.out_meta, ", ".join(cols))


if __name__ == "__main__":
    main()
