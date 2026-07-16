#!/usr/bin/env python3
"""
summarize_hotspot.py -- per-binder breadth of conserved-epitope engagement.

The contact screen (hotspot_contact_screen.py) writes one row per fold (binder x variant). This
collapses it to one row per binder: across the variants it was folded against, in how many does the
minibinder actually engage the conserved 651-670 epitope? That is a sharper, more mechanistic breadth
signal than the global ipTM -- ipTM says "binds somewhere", this says "binds the conserved site, in
how many variants".

Per binder we count the variants where:
    v_epi        the binder contacts >=1 epitope residue
    v_core       ... contacts >=1 core hotspot (F655/F656/E666)
    v_cons_core  ... contacts a CONSERVED core hotspot (present AND identical in that variant)  <- headline
    v_all3_core  ... contacts all 3 core hotspots at once
plus n_folds (variants scored) and mean_min_dist. Designs are ranked broad-first by
(v_cons_core, v_core, v_epi) -- the ones that engage the conserved hotspot across the most variants.

Writes <out_prefix>_by_binder.csv (all binders) and <out_prefix>_ranking.csv (same, sorted broad-first).

Usage
-----
    python3 scripts/summarize_hotspot.py --long 08_hotspot/contacts_long.csv \\
        --out_prefix 08_hotspot/hotspot
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from collections import defaultdict
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--long", required=True, type=Path, help="contacts_long.csv from the contact screen")
    ap.add_argument("--out_prefix", required=True, type=Path)
    args = ap.parse_args()

    agg = defaultdict(lambda: {"n_folds": 0, "v_epi": 0, "v_core": 0, "v_cons_core": 0,
                               "v_all3_core": 0, "sum_min": 0.0, "n_min": 0})
    n_rows = n_skip = 0
    with open(args.long, newline="") as fh:
        for r in csv.DictReader(fh):
            n_rows += 1
            if r.get("status") != "ok":
                n_skip += 1
                continue
            a = agg[r["binder_id"]]
            a["n_folds"] += 1
            a["v_epi"] += int(r["n_epi_contact"]) > 0
            a["v_core"] += int(r["n_core_contact"]) > 0
            a["v_cons_core"] += int(r["n_cons_core_contact"]) > 0
            a["v_all3_core"] += int(r["n_core_contact"]) >= 3
            try:
                a["sum_min"] += float(r["min_dist_epi"]); a["n_min"] += 1
            except (ValueError, KeyError):
                pass

    rows = []
    for bid, a in agg.items():
        rows.append({"binder_id": bid, "n_folds": a["n_folds"], "v_epi": a["v_epi"],
                     "v_core": a["v_core"], "v_cons_core": a["v_cons_core"],
                     "v_all3_core": a["v_all3_core"],
                     "mean_min_dist": round(a["sum_min"] / a["n_min"], 2) if a["n_min"] else "NA"})
    fields = ["binder_id", "n_folds", "v_epi", "v_core", "v_cons_core", "v_all3_core", "mean_min_dist"]

    by_binder = Path(f"{args.out_prefix}_by_binder.csv")
    with open(by_binder, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)

    rows.sort(key=lambda x: (x["v_cons_core"], x["v_core"], x["v_epi"]), reverse=True)
    ranking = Path(f"{args.out_prefix}_ranking.csv")
    with open(ranking, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)

    nb = len(rows)
    log.info("%d fold rows (%d non-ok skipped) -> %d binders", n_rows, n_skip, nb)
    if nb:
        import statistics
        for k in ("v_epi", "v_core", "v_cons_core", "v_all3_core"):
            vals = [x[k] for x in rows]
            log.info("  %-12s per binder: median %g  max %g  | binders with >=1: %d  >=5: %d  >=10: %d",
                     k, statistics.median(vals), max(vals),
                     sum(v >= 1 for v in vals), sum(v >= 5 for v in vals), sum(v >= 10 for v in vals))
        log.info("top binder: %s engages a conserved core hotspot in %d variants (of %d folded)",
                 rows[0]["binder_id"], rows[0]["v_cons_core"], rows[0]["n_folds"])
    log.info("-> %s , %s", by_binder, ranking)


if __name__ == "__main__":
    main()
