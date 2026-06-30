#!/usr/bin/env python3
"""
panel_xlsx_to_fasta.py -- build the variant-panel FASTA(s) from CIDR_panels.xlsx.

The workbook (pfemp1/data/variants/CIDR_panels.xlsx) has one row per CIDR variant and the
columns: 'panel42 (CHM paper)', 'panel30 (Luminex data)', 'panel6 (at Tgen for PepSeq)',
'sequence'. The first three are membership columns (the variant id, or NA if not in that
panel); the breadth screen uses panel42 (John's metric). A variant belongs to a panel iff
its cell in that column is non-NA; the FASTA id is that cell value, the record is 'sequence'.

Usage
-----
    # the 42-variant breadth panel -> the file the pipeline reads
    python scripts/panel_xlsx_to_fasta.py \\
        --xlsx ../data/variants/CIDR_panels.xlsx \\
        --panel 42 \\
        --out inputs/variants/panel.fasta

    # or emit all three for reference (panel42 / panel30 / panel6 .fasta next to --out)
    python scripts/panel_xlsx_to_fasta.py --xlsx ../data/variants/CIDR_panels.xlsx --panel all \\
        --out ../data/variants/panel.fasta
"""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

import openpyxl

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
_ID_CLEAN = re.compile(r"[^a-z0-9]+")
PANEL_KEYS = {"42": "panel42", "30": "panel30", "6": "panel6"}


def _na(v) -> bool:
    return v is None or str(v).strip().upper() in ("NA", "")


def sanitize_id(raw: str) -> str:
    s = _ID_CLEAN.sub("-", str(raw).strip().lower()).strip("-")
    if not s:
        raise ValueError(f"id {raw!r} sanitizes to empty")
    return s


def load_rows(xlsx: Path):
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    rows = list(wb.active.iter_rows(values_only=True))
    hdr = [("" if c is None else str(c)) for c in rows[0]]
    # locate columns by leading token / 'sequence'
    col = {}
    for j, h in enumerate(hdr):
        hl = h.lower()
        for key in ("panel42", "panel30", "panel6"):
            if hl.startswith(key):
                col[key] = j
        if hl.strip() == "sequence":
            col["sequence"] = j
    missing = {"panel42", "panel30", "panel6", "sequence"} - set(col)
    if missing:
        raise SystemExit(f"workbook missing columns {missing}; header was {hdr}")
    return rows[1:], col


def write_panel(rows, col, panel_key: str, out: Path) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    ci, si = col[panel_key], col["sequence"]
    seen: dict[str, str] = {}
    n = 0
    with open(out, "w") as f:
        for r in rows:
            if ci >= len(r) or _na(r[ci]):
                continue
            vid = sanitize_id(r[ci])
            seq = "".join(str(r[si]).split()).upper()
            bad = sorted(set(seq) - VALID_AA)
            if not seq or bad:
                raise SystemExit(f"variant {r[ci]!r}: bad/empty sequence (residues {bad})")
            if vid in seen:
                raise SystemExit(f"sanitized id collision {vid!r} from {r[ci]!r} and {seen[vid]!r}")
            seen[vid] = str(r[ci])
            f.write(f">{vid}\n{seq}\n")
            n += 1
    log.info("%s: wrote %d variants -> %s", panel_key, n, out)
    return n


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xlsx", required=True, type=Path)
    ap.add_argument("--panel", default="42", choices=["42", "30", "6", "all"])
    ap.add_argument("--out", required=True, type=Path,
                    help="output FASTA; for --panel all, sibling panel42/30/6.fasta are written")
    args = ap.parse_args()

    rows, col = load_rows(args.xlsx)
    if args.panel == "all":
        for k, key in PANEL_KEYS.items():
            write_panel(rows, col, key, args.out.with_name(f"panel{k}.fasta"))
    else:
        write_panel(rows, col, PANEL_KEYS[args.panel], args.out)


if __name__ == "__main__":
    main()
