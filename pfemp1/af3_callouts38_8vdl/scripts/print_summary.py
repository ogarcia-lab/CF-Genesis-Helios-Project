#!/usr/bin/env python3
"""Print a compact aligned summary table of all 38 ranked complexes from callouts38_af3_summary.csv."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--csv",
        type=Path,
        default=base_dir / "06_metrics" / "callouts38_af3_summary.csv",
    )
    ap.add_argument("--start_rank", type=int, default=1)
    args = ap.parse_args()

    rows = list(csv.DictReader(args.csv.open(newline="")))
    cols = [
        ("Rk", None, 2, ">"),
        ("Design", "design_id", 10, "<"),
        ("Status", "status", 24, "<"),
        ("Class", "binding_site_class", 14, "<"),
        ("ipTM", "iptm", 5, ">"),
        ("RankSc", "ranking_score", 6, ">"),
        ("iPAE", "mean_ipae", 6, ">"),
        ("hPAE", "min_hotspot_pae", 5, ">"),
        ("Tri", "triad_contacts", 3, ">"),
        ("C7", "c7_epitope_contacts", 5, ">"),
        ("Clash", "fab_c7_clash_atoms_2_5A", 5, ">"),
        ("Pose", "pose_rmsd_to_top_median", 5, ">"),
        ("lx_iPAE", "lx_ipae", 7, ">"),
        ("rankFC", "rank_FC", 6, ">"),
    ]

    header = " ".join(f"{lbl:{align}{w}}" for lbl, _, w, align in cols)
    print(header)
    print("-" * len(header))
    for idx, r in enumerate(rows, 1):
        if idx < args.start_rank:
            continue
        vals = []
        for lbl, key, w, align in cols:
            if key is None:
                v = str(idx)
            elif key == "triad_contacts":
                v = f"{r[key]}/3"
            elif key == "c7_epitope_contacts":
                v = f"{r[key]}/13"
            else:
                v = r.get(key, "NA")
            vals.append(f"{v:{align}{w}}")
        print(" ".join(vals))


if __name__ == "__main__":
    main()
