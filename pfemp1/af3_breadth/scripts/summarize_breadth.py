#!/usr/bin/env python3
"""
summarize_breadth.py -- turn the long per-pair ipTM table into the decision artifact:
which minibinders bind BROADLY across the variant panel (-> worth synthesizing).

Reads iptm_long.csv (from extract_iptm.py) and writes two files:
  1. <out_prefix>_matrix.csv   binder rows x variant columns, cells = ipTM
  2. <out_prefix>_ranking.csv  one row per binder, sorted by breadth, with:
        n_variants            variants screened (non-missing)
        n_bound               # variants with ipTM >= --threshold   <- breadth count
        frac_bound            n_bound / n_variants
        min_iptm              worst-variant ipTM (conservative breadth floor)
        mean_iptm, median_iptm
        worst_variant         which variant the binder is weakest against

Default ranking key is (n_bound desc, min_iptm desc): a broad binder beats a binder
that is excellent on a couple variants but blind to the rest. n_bound here is exactly the
"how many of the 42 CIDR variants have ipTM > threshold" metric that worked last round
(John's heatmap); the default threshold is 0.85 to match that. --metric chooses which
column to tabulate (iptm or iptm_AB).

--select_top N additionally writes <out_prefix>_selected.csv with the top-N binders by
breadth -- the pick list for the DP4 array (e.g. choose ~10,000 of ~20,000 LX designs).

Usage
-----
    python scripts/summarize_breadth.py \\
        --long       06_metrics/iptm_long.csv \\
        --out_prefix 06_metrics/breadth \\
        --threshold  0.85 \\
        --metric     iptm \\
        --select_top 10000
"""

from __future__ import annotations

import argparse
import csv
import logging
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--long", required=True, type=Path)
    ap.add_argument("--out_prefix", required=True, type=Path)
    ap.add_argument("--threshold", type=float, default=0.85,
                    help="ipTM >= this counts as 'bound' for the breadth tally "
                         "(default 0.85, matching last round's 42-CIDR metric)")
    ap.add_argument("--metric", default="iptm", choices=["iptm", "iptm_AB"],
                    help="which ipTM column to summarize (default: iptm, the global value)")
    ap.add_argument("--select_top", type=int, default=0,
                    help="also write <prefix>_selected.csv with the top-N binders by breadth "
                         "(the DP4 pick list); 0 = skip")
    args = ap.parse_args()

    # cell[binder][variant] = value; collect variant order as first-seen
    cell: dict[str, dict[str, float]] = defaultdict(dict)
    variants: list[str] = []
    binders: list[str] = []
    with open(args.long, newline="") as f:
        for r in csv.DictReader(f):
            b, v = r["binder_id"], r["variant_id"]
            if b not in cell:
                binders.append(b)
            if v not in variants:
                variants.append(v)
            raw = r.get(args.metric)
            try:
                cell[b][v] = float(raw) if raw not in (None, "") else None
            except ValueError:
                cell[b][v] = None

    variants.sort()
    binders.sort()
    log.info("%d binders x %d variants; metric=%s threshold=%.3f",
             len(binders), len(variants), args.metric, args.threshold)

    out_matrix = args.out_prefix.with_name(args.out_prefix.name + "_matrix.csv")
    out_rank = args.out_prefix.with_name(args.out_prefix.name + "_ranking.csv")
    out_matrix.parent.mkdir(parents=True, exist_ok=True)

    # --- matrix ---
    with open(out_matrix, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["binder_id", *variants])
        for b in binders:
            w.writerow([b, *("" if cell[b].get(v) is None else f"{cell[b][v]:.4f}"
                             for v in variants)])

    # --- ranking ---
    summ = []
    for b in binders:
        vals = [(v, cell[b].get(v)) for v in variants]
        present = [(v, x) for v, x in vals if x is not None]
        xs = [x for _, x in present]
        n_var = len(present)
        n_bound = sum(1 for x in xs if x >= args.threshold)
        worst_v = min(present, key=lambda t: t[1])[0] if present else ""
        summ.append({
            "binder_id": b,
            "n_variants": n_var,
            "n_bound": n_bound,
            "frac_bound": round(n_bound / n_var, 4) if n_var else 0.0,
            "min_iptm": round(min(xs), 4) if xs else None,
            "mean_iptm": round(mean(xs), 4) if xs else None,
            "median_iptm": round(median(xs), 4) if xs else None,
            "worst_variant": worst_v,
            "n_missing": len(variants) - n_var,
        })

    # broad first: most variants bound, then highest worst-case ipTM
    summ.sort(key=lambda d: (d["n_bound"], d["min_iptm"] if d["min_iptm"] is not None else -1),
              reverse=True)

    fields = ["binder_id", "n_variants", "n_bound", "frac_bound",
              "min_iptm", "mean_iptm", "median_iptm", "worst_variant", "n_missing"]
    with open(out_rank, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(summ)

    if args.select_top and args.select_top > 0:
        out_sel = args.out_prefix.with_name(args.out_prefix.name + "_selected.csv")
        picked = summ[: args.select_top]
        with open(out_sel, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(picked)
        cutoff = picked[-1] if picked else None
        log.info("Selected top %d of %d binders -> %s", len(picked), len(summ), out_sel)
        if cutoff:
            log.info("Selection cutoff at rank %d: n_bound=%d, min_iptm=%s",
                     len(picked), cutoff["n_bound"], cutoff["min_iptm"])

    log.info("Matrix  -> %s", out_matrix)
    log.info("Ranking -> %s", out_rank)
    if summ:
        top = summ[0]
        log.info("Top breadth: %s  (%d/%d variants >= %.2f, min ipTM %.3f)",
                 top["binder_id"], top["n_bound"], top["n_variants"],
                 args.threshold, top["min_iptm"] if top["min_iptm"] is not None else float("nan"))


if __name__ == "__main__":
    main()
