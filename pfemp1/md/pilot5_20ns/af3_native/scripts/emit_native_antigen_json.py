#!/usr/bin/env python3
"""Emit the Stage 1 AF3 data-pipeline JSON for the 719-aa HB3VAR03 NTS-DBLalpha-CIDRalpha1.4 headgroup."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_single_fasta(path: Path) -> tuple[str, str]:
    """Read and validate a single-record protein FASTA file."""
    header = None
    chunks: list[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                raise ValueError(f"Expected 1 FASTA record in {path}")
            header = line[1:].strip().split()[0]
        else:
            chunks.append(line)
    if header is None or not chunks:
        raise ValueError(f"Empty FASTA: {path}")
    seq = "".join(chunks).upper()
    bad = sorted(set(seq) - VALID_AA)
    if bad:
        raise ValueError(f"{path}: non-standard amino acids {bad}")
    return header, seq


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--target_fasta",
        type=Path,
        default=base_dir / "inputs" / "hb3var03_1_719.fasta",
    )
    ap.add_argument(
        "--out_json",
        type=Path,
        default=base_dir / "inputs" / "antigen" / "hb3var03_1_719__antigen.json",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    args = ap.parse_args()

    _, seq = read_single_fasta(args.target_fasta)
    job_name = "hb3var03_1_719__antigen"
    payload = {
        "name": job_name,
        "modelSeeds": args.seeds,
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": seq,
                }
            }
        ],
        "dialect": "alphafold3",
        "version": 1,
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"Wrote {args.out_json} (name={job_name}, len={len(seq)}, seeds={args.seeds})")


if __name__ == "__main__":
    main()
