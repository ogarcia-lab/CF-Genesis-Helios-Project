#!/usr/bin/env python3
"""Prepare and cross-verify inputs for the 38-callout AF3 complex run against HB3VAR03 CIDRalpha1.4."""

from __future__ import annotations

import argparse
import csv
import io
import sys
import zipfile
from collections import Counter
from pathlib import Path

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
TARGET_ID = "cidra1-4-hb3var03-hb3"
EXPECTED_TARGET_LEN = 252
EXPECTED_BINDER_LEN = 103
EXPECTED_COUNT = 38


def read_fasta_dict(path: Path) -> dict[str, str]:
    """Parse a FASTA file into {record_id: sequence}."""
    records: dict[str, str] = {}
    cur: str | None = None
    buf: list[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur is not None:
                records[cur] = "".join(buf).upper()
            cur = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line)
    if cur is not None:
        records[cur] = "".join(buf).upper()
    return records


def validate_seq(seq: str, label: str, expected_len: int | None = None) -> str:
    """Validate standard 20-AA sequence and optional length."""
    clean = "".join(seq.split()).upper()
    bad = sorted(set(clean) - VALID_AA)
    if bad:
        raise ValueError(f"{label}: non-standard amino acids {bad}")
    if expected_len is not None and len(clean) != expected_len:
        raise ValueError(f"{label}: expected length {expected_len}, got {len(clean)}")
    return clean


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent
    repo_dir = pfemp1_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel6", type=Path, default=pfemp1_dir / "data" / "variants" / "panel6.fasta")
    ap.add_argument("--callouts_zip", type=Path, default=repo_dir / "_data" / "callouts38_minibinders.zip")
    ap.add_argument("--to_order", type=Path, default=pfemp1_dir / "analysis_v2" / "results" / "toOrder.csv")
    ap.add_argument("--callouts_csv", type=Path, default=pfemp1_dir / "analysis_v2" / "results" / "callouts_38.csv")
    ap.add_argument("--binders_613", type=Path, default=pfemp1_dir / "analysis_v2" / "results" / "CIDRa14_binders_613.csv")
    ap.add_argument("--prior_binders", type=Path, default=pfemp1_dir / "af3_callouts38" / "inputs" / "binders.csv")
    ap.add_argument("--out_dir", type=Path, default=base_dir / "inputs")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Extract and validate target CIDRalpha1.4 sequence
    panel = read_fasta_dict(args.panel6)
    if TARGET_ID not in panel:
        raise SystemExit(f"{TARGET_ID} not found in {args.panel6}")
    target_seq = validate_seq(panel[TARGET_ID], TARGET_ID, EXPECTED_TARGET_LEN)
    target_fasta = args.out_dir / "target_cidra1_4.fasta"
    target_fasta.write_text(f">{TARGET_ID}\n{target_seq}\n")

    # 2. Load and cross-verify the 38 minibinders across all four sources
    with zipfile.ZipFile(args.callouts_zip) as zf:
        zip_text = zf.read("callouts38_minibinders/cleaned/manifest.csv").decode("utf-8")
        zip_rows = list(csv.DictReader(io.StringIO(zip_text)))

    to_order_rows = list(csv.DictReader(args.to_order.open(newline="")))
    callouts_rows = list(csv.DictReader(args.callouts_csv.open(newline="")))
    prior_binders_rows = list(csv.DictReader(args.prior_binders.open(newline="")))
    b613_rows = list(csv.DictReader(args.binders_613.open(newline="")))

    zip_map = {r["design_id"]: r for r in zip_rows}
    to_order_map = {r["id"]: validate_seq(r["sequence"], f"toOrder:{r['id']}", EXPECTED_BINDER_LEN) for r in to_order_rows}
    callouts_map = {r["id"]: r for r in callouts_rows}
    prior_map = {r["binder_id"]: validate_seq(r["sequence"], f"prior:{r['binder_id']}", EXPECTED_BINDER_LEN) for r in prior_binders_rows}
    b613_map = {r["id"]: r for r in b613_rows}

    for label, d in [
        ("zip_manifest", zip_map),
        ("toOrder", to_order_map),
        ("callouts_38", callouts_map),
        ("prior_binders", prior_map),
    ]:
        if len(d) != EXPECTED_COUNT:
            raise SystemExit(f"{label}: expected {EXPECTED_COUNT} designs, got {len(d)}")

    if set(zip_map) != set(to_order_map) or set(zip_map) != set(callouts_map) or set(zip_map) != set(prior_map):
        raise SystemExit("Design ID mismatch across source tables")

    for bid in to_order_map:
        z_seq = validate_seq(zip_map[bid]["sequence"], f"zip:{bid}", EXPECTED_BINDER_LEN)
        c_seq = validate_seq(callouts_map[bid]["sequence"], f"callouts:{bid}", EXPECTED_BINDER_LEN)
        if not (to_order_map[bid] == z_seq == c_seq == prior_map[bid]):
            raise SystemExit(f"Sequence mismatch for {bid}")
        if callouts_map[bid]["status"] != zip_map[bid]["status"]:
            raise SystemExit(f"Status mismatch for {bid}")

    # Preserve callouts_38 order (grouped by status, then rank)
    ordered_ids = [r["id"] for r in callouts_rows]

    binders_csv = args.out_dir / "binders.csv"
    with binders_csv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "sequence"])
        for bid in ordered_ids:
            w.writerow([bid, to_order_map[bid]])

    manifest_fields = [
        "design_id",
        "status",
        "group_rank",
        "rank_FC",
        "length",
        "sequence",
        "pepseq_baseline",
        "in_cidra14_613",
        "FC_CIDRa1.4",
        "FC_CIDRa1.1",
        "FC_CIDRa1.5a",
        "FC_CIDRa1.6b",
        "FC_CIDRa1.7",
        "FC_CIDRa1.8a",
        "cidra14_fisher_p",
        "cidra14_log2FC",
        "lx_ipae",
        "lx_pae",
        "lx_plddt",
        "lx_plddt_binder",
        "lx_rmsd",
        "prior_monomer_plddt",
        "prior_af3_iptm",
        "prior_af3_iface_pae",
        "prior_n_epi_contact",
        "prior_n_core_contact",
        "prior_min_dist_epitope",
    ]
    manifest_csv = args.out_dir / "manifest.csv"
    status_counts: Counter[str] = Counter()
    n_in_613 = 0
    with manifest_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=manifest_fields)
        w.writeheader()
        for bid in ordered_ids:
            zr = zip_map[bid]
            cr = callouts_map[bid]
            r613 = b613_map.get(bid)
            if r613 is not None:
                n_in_613 += 1
            status_counts[cr["status"]] += 1
            w.writerow(
                {
                    "design_id": bid,
                    "status": cr["status"],
                    "group_rank": cr["rank"],
                    "rank_FC": cr["rank_FC"],
                    "length": zr["length"],
                    "sequence": to_order_map[bid],
                    "pepseq_baseline": cr["baseline"],
                    "in_cidra14_613": "1" if r613 is not None else "0",
                    "FC_CIDRa1.4": r613["FC_CIDRa1.4"] if r613 else "NA",
                    "FC_CIDRa1.1": r613["FC_CIDRa1.1"] if r613 else "NA",
                    "FC_CIDRa1.5a": r613["FC_CIDRa1.5a"] if r613 else "NA",
                    "FC_CIDRa1.6b": r613["FC_CIDRa1.6b"] if r613 else "NA",
                    "FC_CIDRa1.7": r613["FC_CIDRa1.7"] if r613 else "NA",
                    "FC_CIDRa1.8a": r613["FC_CIDRa1.8a"] if r613 else "NA",
                    "cidra14_fisher_p": r613["fisher_p"] if r613 else "NA",
                    "cidra14_log2FC": r613["log2FC"] if r613 else "NA",
                    "lx_ipae": zr["lx_ipae"],
                    "lx_pae": cr["pae"],
                    "lx_plddt": zr["lx_plddt"],
                    "lx_plddt_binder": cr["plddt_binder"],
                    "lx_rmsd": cr["rmsd"],
                    "prior_monomer_plddt": zr["binder_plddt"],
                    "prior_af3_iptm": zr["af3_iptm_on_target"],
                    "prior_af3_iface_pae": zr["af3_iface_pae_on_target"],
                    "prior_n_epi_contact": zr["n_epi_contact"],
                    "prior_n_core_contact": zr["n_core_contact"],
                    "prior_min_dist_epitope": zr["min_dist_epitope"],
                }
            )

    print(f"Wrote {target_fasta} ({TARGET_ID}, {len(target_seq)} aa)")
    print(f"Wrote {binders_csv} ({len(ordered_ids)} binders, all {EXPECTED_BINDER_LEN} aa)")
    print(f"Wrote {manifest_csv} ({len(ordered_ids)} rows, {n_in_613}/38 in CIDRa14_binders_613)")
    print(f"Status breakdown: {dict(status_counts)}")


if __name__ == "__main__":
    main()
