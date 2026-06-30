#!/usr/bin/env python3
"""
lx_to_binders_csv.py -- turn a Latent-X design dump into the binders.csv that
emit_af3_jsons.py expects.

The LX dump (e.g. pfemp1/data/lx/LX_20260626.csv.zip) is one row per generation with
columns: batch_uuid,uuid,binder_file,sequence,passes,plddt,ipae,pae,rmsd,plddt_binder,
iptm,target,hotspots. We keep only the designs that pass LX's own filters (passes==TRUE)
and emit binder_id=uuid, sequence. Those are the ~20k taken forward to the AF3 breadth
screen.

Reads the .zip directly (no need to unzip the 176 MB CSV) or a plain .csv.

Usage
-----
    python scripts/lx_to_binders_csv.py \\
        --lx   ../data/lx/LX_20260626.csv.zip \\
        --out  inputs/binders.csv
    # keep everything (not just passing):  --all
"""

from __future__ import annotations

import argparse
import csv
import io
import logging
import zipfile
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def open_lx(path: Path) -> io.TextIOBase:
    """Open the LX table whether it's a .zip (single CSV inside) or a plain .csv."""
    if path.suffix == ".zip":
        zf = zipfile.ZipFile(path)
        names = [n for n in zf.namelist()
                 if n.lower().endswith(".csv") and not n.startswith("__MACOSX")]
        if len(names) != 1:
            raise SystemExit(f"expected one CSV in {path}, found {names}")
        return io.TextIOWrapper(zf.open(names[0]), encoding="utf-8")
    return open(path, newline="")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lx", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--all", action="store_true",
                    help="keep all designs, not just passes==TRUE")
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)

    n_total = n_kept = n_bad = 0
    seen_ids: set[str] = set()
    with open_lx(args.lx) as fh, open(args.out, "w", newline="") as out:
        r = csv.DictReader(fh)
        for col in ("uuid", "sequence", "passes"):
            if col not in (r.fieldnames or []):
                raise SystemExit(f"LX CSV missing column {col!r}; got {r.fieldnames}")
        w = csv.writer(out)
        w.writerow(["binder_id", "sequence"])
        for row in r:
            n_total += 1
            if not args.all and row["passes"].strip().upper() not in ("TRUE", "1", "YES"):
                continue
            uuid = row["uuid"].strip()
            seq = "".join(row["sequence"].split()).upper()
            if not uuid or not seq or set(seq) - VALID_AA:
                n_bad += 1
                continue
            if uuid in seen_ids:
                raise SystemExit(f"duplicate uuid {uuid!r} in LX dump")
            seen_ids.add(uuid)
            w.writerow([uuid, seq])
            n_kept += 1

    log.info("LX rows: %d total; kept %d (%s); skipped %d malformed",
             n_total, n_kept, "all" if args.all else "passes==TRUE", n_bad)
    log.info("binders -> %s", args.out)


if __name__ == "__main__":
    main()
