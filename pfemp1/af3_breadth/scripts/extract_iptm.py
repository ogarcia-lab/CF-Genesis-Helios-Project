#!/usr/bin/env python3
"""
extract_iptm.py -- one pass over the AF3 breadth-screen outputs -> one long CSV,
one row per (binder, variant) pair. Every downstream breadth call reads from this.

For each prediction we read <out_dir>/<pred_id>/*_summary_confidences.json (AF3 0.3.x)
and pull the confidences that matter for "does this binder grab this variant":
    iptm                  global interface pTM (headline breadth metric)
    ptm                   global pTM
    ranking_score         AF3's own ranking scalar
    iptm_AB               chain_pair_iptm off-diagonal (A=variant, B=binder) -- the
                          direct A:B interface confidence
    chain_pair_pae_min_AB chain_pair_pae_min off-diagonal (lower = tighter interface)
    has_clash, fraction_disordered

Joined against the emit-stage manifest so each row carries binder_id / variant_id.

Usage
-----
    python scripts/extract_iptm.py \\
        --af3_out_dir 05_af3/outputs \\
        --manifest    05_af3/inputs_manifest.csv \\
        --out         06_metrics/iptm_long.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

# chain order in the emitted JSON: index 0 = A (variant), index 1 = B (binder)
A_IDX, B_IDX = 0, 1


def _to_float(x):
    try:
        return float(x) if x is not None else None
    except (TypeError, ValueError):
        return None


def _offdiag(matrix, i, j):
    """matrix[i][j] from an AF3 NxN confidence matrix, guarding shape."""
    try:
        return _to_float(matrix[i][j])
    except (TypeError, IndexError, KeyError):
        return None


def find_summary(pred_dir: Path) -> Path | None:
    """AF3 writes <name>_summary_confidences.json at the top of the prediction dir."""
    p = next(iter(pred_dir.glob("*_summary_confidences.json")), None)
    if p is None:
        p = next(iter(pred_dir.rglob("summary_confidences.json")), None)
    return p


def read_summary(pred_dir: Path) -> dict:
    out = {k: None for k in
           ("iptm", "ptm", "ranking_score", "iptm_AB",
            "chain_pair_pae_min_AB", "has_clash", "fraction_disordered")}
    sp = find_summary(pred_dir)
    if sp is None:
        out["status"] = "no_summary"
        return out
    try:
        d = json.loads(sp.read_text())
    except (json.JSONDecodeError, OSError) as e:
        out["status"] = f"bad_summary:{e.__class__.__name__}"
        return out

    out["iptm"] = _to_float(d.get("iptm"))
    out["ptm"] = _to_float(d.get("ptm"))
    out["ranking_score"] = _to_float(d.get("ranking_score"))
    out["has_clash"] = _to_float(d.get("has_clash"))
    out["fraction_disordered"] = _to_float(d.get("fraction_disordered"))
    cpi = d.get("chain_pair_iptm")
    if cpi is not None:
        out["iptm_AB"] = _offdiag(cpi, A_IDX, B_IDX)
    cpp = d.get("chain_pair_pae_min")
    if cpp is not None:
        out["chain_pair_pae_min_AB"] = _offdiag(cpp, A_IDX, B_IDX)
    out["status"] = "ok"
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--af3_out_dir", required=True, type=Path)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    with open(args.manifest, newline="") as f:
        rows = list(csv.DictReader(f))
    log.info("Manifest: %d pairs", len(rows))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["pred_id", "binder_id", "variant_id",
              "iptm", "iptm_AB", "ptm", "ranking_score",
              "chain_pair_pae_min_AB", "has_clash", "fraction_disordered", "status"]

    n_ok = n_missing = 0
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            pred_id = r["pred_id"]
            pred_dir = args.af3_out_dir / pred_id
            if not pred_dir.is_dir():
                rec = {k: None for k in fields}
                rec.update(pred_id=pred_id, binder_id=r["binder_id"],
                           variant_id=r["variant_id"], status="missing_dir")
                w.writerow(rec)
                n_missing += 1
                continue
            s = read_summary(pred_dir)
            s.update(pred_id=pred_id, binder_id=r["binder_id"], variant_id=r["variant_id"])
            w.writerow({k: s.get(k) for k in fields})
            if s.get("status") == "ok":
                n_ok += 1
            else:
                n_missing += 1

    log.info("Wrote %s  (%d ok, %d missing/failed)", args.out, n_ok, n_missing)
    if n_missing:
        log.warning("%d pairs have no usable summary -- resubmit the array to fill gaps "
                    "(finished ones are skipped via _DONE).", n_missing)


if __name__ == "__main__":
    main()
