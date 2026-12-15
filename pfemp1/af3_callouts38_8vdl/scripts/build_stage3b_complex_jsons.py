#!/usr/bin/env python3
"""Build and validate 38 paired AF3 complex JSONs using cached Chain A MSA/templates and MSA-free Chain B."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
_ID_CLEAN = re.compile(r"[^a-z0-9]+")


def sanitize_id(raw: str) -> str:
    s = _ID_CLEAN.sub("-", raw.strip().lower()).strip("-")
    if not s:
        raise ValueError(f"Empty sanitized ID from {raw!r}")
    return s


def read_single_fasta(path: Path) -> tuple[str, str]:
    header = None
    chunks: list[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                raise ValueError(f"Expected 1 record in {path}")
            header = line[1:].strip().split()[0]
        else:
            chunks.append(line)
    if header is None or not chunks:
        raise ValueError(f"No sequence in {path}")
    return sanitize_id(header), "".join(chunks).upper()


def read_binders(path: Path) -> list[tuple[str, str, str]]:
    """Return [(orig_binder_id, sanitized_binder_id, sequence), ...]."""
    out: list[tuple[str, str, str]] = []
    with path.open(newline="") as fh:
        rdr = csv.DictReader(fh)
        for row in rdr:
            bid = row["binder_id"].strip()
            seq = "".join(row["sequence"].split()).upper()
            bad = sorted(set(seq) - VALID_AA)
            if bad:
                raise ValueError(f"{bid}: invalid residues {bad}")
            out.append((bid, sanitize_id(bid), seq))
    if not out:
        raise SystemExit(f"No binders found in {path}")
    return out


def validate_complex_dir(json_dir: Path, expected_target_seq: str, expected_seeds: list[int], expected_count: int = 38) -> None:
    files = sorted(json_dir.glob("*.json"))
    if len(files) != expected_count:
        raise SystemExit(f"Expected {expected_count} JSONs in {json_dir}, found {len(files)}")
    seen_names: set[str] = set()
    for jf in files:
        obj = json.loads(jf.read_text())
        if obj.get("dialect") != "alphafold3":
            raise SystemExit(f"{jf.name}: invalid dialect {obj.get('dialect')!r}")
        if obj.get("version") not in (1, 2):
            raise SystemExit(f"{jf.name}: unexpected version {obj.get('version')!r}")
        name = obj.get("name", "")
        if not name or name != jf.stem or name in seen_names:
            raise SystemExit(f"{jf.name}: invalid or duplicate name {name!r}")
        seen_names.add(name)
        if obj.get("modelSeeds") != expected_seeds:
            raise SystemExit(f"{jf.name}: modelSeeds {obj.get('modelSeeds')} != {expected_seeds}")
        seqs = obj.get("sequences", [])
        if len(seqs) != 2:
            raise SystemExit(f"{jf.name}: expected 2 chains, got {len(seqs)}")
        pa = seqs[0].get("protein")
        pb = seqs[1].get("protein")
        if not pa or not pb:
            raise SystemExit(f"{jf.name}: missing protein entry")
        if pa.get("id") != "A" or pa.get("sequence") != expected_target_seq:
            raise SystemExit(f"{jf.name}: Chain A mismatch")
        if not isinstance(pa.get("unpairedMsa"), str) or pa["unpairedMsa"].count(">") < 2:
            raise SystemExit(f"{jf.name}: Chain A unpairedMsa must contain >= 2 sequences")
        if not isinstance(pa.get("pairedMsa"), str):
            raise SystemExit(f"{jf.name}: Chain A pairedMsa must be a string")
        if not isinstance(pa.get("templates"), list):
            raise SystemExit(f"{jf.name}: Chain A templates must be a list")
        if pb.get("id") != "B" or len(pb.get("sequence", "")) != 103:
            raise SystemExit(f"{jf.name}: Chain B must be id='B' with 103 aa")
        if pb.get("unpairedMsa") != "" or pb.get("pairedMsa") != "" or pb.get("templates") != []:
            raise SystemExit(f"{jf.name}: Chain B must have empty unpairedMsa/pairedMsa and [] templates")
    print(f"Validated {len(files)} AF3 complex JSONs in {json_dir}: schema OK")


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--antigen_data_json",
        type=Path,
        default=base_dir / "05_af3" / "msa" / "cidra1-4-hb3var03-hb3__antigen" / "cidra1-4-hb3var03-hb3__antigen_data.json",
    )
    ap.add_argument("--binders", type=Path, default=base_dir / "inputs" / "binders.csv")
    ap.add_argument("--target_fasta", type=Path, default=base_dir / "inputs" / "target_cidra1_4.fasta")
    ap.add_argument("--out_dir", type=Path, default=base_dir / "05_af3" / "inputs" / "complexes")
    ap.add_argument("--manifest", type=Path, default=base_dir / "05_af3" / "inputs_manifest.csv")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--allow_shallow_msa", action="store_true", help="Allow <=1 MSA sequence (for testing only)")
    ap.add_argument("--validate_only", action="store_true", help="Validate existing JSONs in --out_dir without writing")
    args = ap.parse_args()

    target_id, target_seq = read_single_fasta(args.target_fasta)
    if args.validate_only:
        validate_complex_dir(args.out_dir, target_seq, args.seeds)
        return

    if not args.antigen_data_json.exists():
        raise SystemExit(f"Missing Stage 3a data JSON: {args.antigen_data_json}")

    antigen_job = json.loads(args.antigen_data_json.read_text())
    seqs = antigen_job.get("sequences", [])
    if len(seqs) != 1 or "protein" not in seqs[0]:
        raise SystemExit(f"Expected 1 protein entry in {args.antigen_data_json}")

    chain_a = seqs[0]["protein"]
    if chain_a.get("sequence") != target_seq:
        raise SystemExit("Chain A sequence in antigen_data_json does not match target_fasta")

    unpaired_msa = chain_a.get("unpairedMsa", "")
    paired_msa = chain_a.get("pairedMsa", "")
    templates = chain_a.get("templates")
    if not isinstance(unpaired_msa, str) or not isinstance(paired_msa, str) or not isinstance(templates, list):
        raise SystemExit("Chain A in antigen_data_json is missing unpairedMsa/pairedMsa/templates")
    if unpaired_msa.count(">") <= 1 and not args.allow_shallow_msa:
        raise SystemExit(
            f"Chain A unpairedMsa depth is {unpaired_msa.count('>')}; refusing to emit 38 complexes with shallow MSA"
        )

    binders = read_binders(args.binders)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)

    version = antigen_job.get("version", 2)
    seen_pred: set[str] = set()
    manifest_rows: list[dict[str, str]] = []

    for orig_bid, san_bid, bseq in binders:
        pred_id = f"{san_bid}__{target_id}"
        if pred_id in seen_pred:
            raise SystemExit(f"Duplicate pred_id {pred_id!r}")
        seen_pred.add(pred_id)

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
                        "sequence": bseq,
                        "unpairedMsa": "",
                        "pairedMsa": "",
                        "templates": [],
                    }
                },
            ],
            "dialect": "alphafold3",
            "version": version,
        }
        out_json = args.out_dir / f"{pred_id}.json"
        out_json.write_text(json.dumps(payload, indent=2) + "\n")
        manifest_rows.append(
            {
                "pred_id": pred_id,
                "binder_id": orig_bid,
                "variant_id": target_id,
                "json_file": out_json.name,
            }
        )

    with args.manifest.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pred_id", "binder_id", "variant_id", "json_file"])
        w.writeheader()
        w.writerows(manifest_rows)

    print(
        f"Wrote {len(manifest_rows)} complex JSONs -> {args.out_dir} "
        f"(Chain A MSA depth={unpaired_msa.count('>')}, templates={len(templates)}; "
        f"Chain B MSA-free, seeds={args.seeds})"
    )
    print(f"Wrote manifest -> {args.manifest}")


if __name__ == "__main__":
    main()
