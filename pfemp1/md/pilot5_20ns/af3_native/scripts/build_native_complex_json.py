#!/usr/bin/env python3
"""Build AF3 complex JSON for System 5: HB3VAR03 1-719 (NTS-DBLalpha-CIDRalpha1.4) + DP4_15715."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_single_fasta(path: Path) -> str:
    """Read single-record FASTA sequence."""
    chunks = [l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith(">")]
    seq = "".join(chunks).upper()
    if len(seq) != 719:
        raise ValueError(f"Expected 719 aa in {path}, got {len(seq)}")
    return seq


def get_binder_seq(manifest_csv: Path, design_id: str) -> str:
    """Look up binder sequence from callouts38_8vdl manifest.csv."""
    with manifest_csv.open(newline="") as fh:
        for row in csv.DictReader(fh):
            if row["design_id"].strip() == design_id:
                return "".join(row["sequence"].split()).upper()
    raise SystemExit(f"Design {design_id!r} not found in {manifest_csv}")


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent.parent.parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--antigen_data_json",
        type=Path,
        default=base_dir / "05_af3" / "msa" / "hb3var03_1_719__antigen" / "hb3var03_1_719__antigen_data.json",
    )
    ap.add_argument("--target_fasta", type=Path, default=base_dir / "inputs" / "hb3var03_1_719.fasta")
    ap.add_argument(
        "--manifest",
        type=Path,
        default=pfemp1_dir / "af3_callouts38_8vdl" / "inputs" / "manifest.csv",
    )
    ap.add_argument("--design_id", type=str, default="DP4_15715")
    ap.add_argument(
        "--out_json",
        type=Path,
        default=base_dir / "05_af3" / "inputs" / "complex" / "dp4-15715__hb3var03-1-719.json",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    args = ap.parse_args()

    if not args.antigen_data_json.exists():
        raise SystemExit(f"Missing Stage 1 data JSON: {args.antigen_data_json}")

    target_seq = read_single_fasta(args.target_fasta)
    binder_seq = get_binder_seq(args.manifest, args.design_id)

    antigen_job = json.loads(args.antigen_data_json.read_text())
    chain_a = antigen_job["sequences"][0]["protein"]
    if chain_a.get("sequence") != target_seq:
        raise SystemExit("Chain A sequence in antigen_data_json does not match hb3var03_1_719.fasta")

    unpaired_msa = chain_a.get("unpairedMsa", "")
    paired_msa = chain_a.get("pairedMsa", "")
    templates = chain_a.get("templates", [])
    if unpaired_msa.count(">") < 2:
        raise SystemExit(f"Refusing to build complex JSON with shallow Chain A MSA ({unpaired_msa.count('>')})")

    pred_id = args.out_json.stem
    payload = {
        "name": pred_id,
        "modelSeeds": args.seeds,
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": target_seq,
                    "unpairedMsa": unpaired_msa,
                    "pairedMsa": paired_msa,
                    "templates": templates,
                }
            },
            {
                "protein": {
                    "id": "B",
                    "sequence": binder_seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": [],
                }
            },
        ],
        "dialect": "alphafold3",
        "version": antigen_job.get("version", 2),
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")
    print(
        f"Wrote {args.out_json} (Chain A=719 aa, MSA={unpaired_msa.count('>')}, "
        f"templates={len(templates)}; Chain B={args.design_id} {len(binder_seq)} aa MSA-free)"
    )


if __name__ == "__main__":
    main()
