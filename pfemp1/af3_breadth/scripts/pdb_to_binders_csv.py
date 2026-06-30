#!/usr/bin/env python3
"""
pdb_to_binders_csv.py -- helper: pull minibinder sequences out of design PDBs into the
binders.csv (binder_id,sequence) that emit_af3_jsons.py expects.

Use this when the designs arrive as PDBs (e.g. the BindCraft set, where chain B is the
binder and chain A is the target). When the intern/John instead hand you a CSV/list of
sequences, you don't need this -- just point emit_af3_jsons.py at that CSV.

Usage
-----
    python scripts/pdb_to_binders_csv.py \\
        --pdb_glob '../../bindcraft_8vdl_example/*.pdb' \\
        --chain B \\
        --out inputs/binders.csv
"""

from __future__ import annotations

import argparse
import csv
import glob
from pathlib import Path

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "UNK": "X",
}


def chain_seq(pdb: Path, chain: str) -> str:
    seen, out = set(), []
    with open(pdb) as f:
        for line in f:
            if not line.startswith("ATOM") or line[21] != chain:
                continue
            res_seq = line[22:26].strip()
            if res_seq in seen:
                continue
            seen.add(res_seq)
            out.append(line[17:20].strip())
    return "".join(AA3_TO_1.get(r.upper(), "X") for r in out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb_glob", required=True, help="quote it so the shell doesn't expand")
    ap.add_argument("--chain", default="B", help="binder chain id (default B)")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    pdbs = sorted(glob.glob(args.pdb_glob))
    if not pdbs:
        raise SystemExit(f"no PDBs matched {args.pdb_glob!r}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["binder_id", "sequence"])
        for p in pdbs:
            seq = chain_seq(Path(p), args.chain)
            if not seq:
                print(f"WARN no chain {args.chain} in {p}")
                continue
            w.writerow([Path(p).stem, seq])
            n += 1
    print(f"Wrote {n} binders -> {args.out}")


if __name__ == "__main__":
    main()
