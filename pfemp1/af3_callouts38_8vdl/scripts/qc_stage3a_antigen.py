#!/usr/bin/env python3
"""Inspect Stage 3a antigen MSA/templates and optional fold QC against crystal 8VDL Chain C."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from struct_utils import (
    ca_rmsd_paired,
    extract_ca_and_plddt,
    mean,
    median,
    parse_cif_atoms,
    parse_pdb_atoms,
)


def msa_depth(msa: str | None) -> int:
    return msa.count(">") if msa else 0


def read_single_fasta(path: Path) -> tuple[str, str]:
    header = None
    chunks: list[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            header = line[1:].strip().split()[0]
        else:
            chunks.append(line)
    if header is None or not chunks:
        raise ValueError(f"Empty FASTA: {path}")
    return header, "".join(chunks).upper()


def summarize_fold_model(
    cif_path: Path,
    vdl_ca: dict[int, tuple[float, float, float]],
    res_map: dict,
) -> dict[str, float | int]:
    atoms = parse_cif_atoms(cif_path, chains={"A"})
    pred_ca, pred_plddt = extract_ca_and_plddt(atoms, "A")
    all_plddt = [pred_plddt[r] for r in sorted(pred_plddt)]

    eb_af3 = res_map["eb_ebs_motif"]["af3_resnums"]
    eb_vdl = res_map["eb_ebs_motif"]["vdl_resnums"]
    eb_plddt = [pred_plddt[r] for r in eb_af3 if r in pred_plddt]

    dw_af3 = res_map["design_window"]["af3_resnums"]
    dw_vdl = res_map["design_window"]["vdl_resnums"]

    all_pairs = [(af3_r, int(vdl_r)) for vdl_r, af3_r in res_map["resolved_vdl_to_af3"].items()]
    eb_pairs = list(zip(eb_af3, eb_vdl))
    dw_pairs = list(zip(dw_af3, dw_vdl))

    _, _, rmsd_all, n_all = ca_rmsd_paired(pred_ca, vdl_ca, all_pairs)
    _, _, rmsd_eb, n_eb = ca_rmsd_paired(pred_ca, vdl_ca, eb_pairs)
    _, _, rmsd_dw, n_dw = ca_rmsd_paired(pred_ca, vdl_ca, dw_pairs)

    return {
        "n_res": len(all_plddt),
        "plddt_mean": mean(all_plddt),
        "plddt_median": median(all_plddt),
        "eb_plddt_mean": mean(eb_plddt),
        "eb_plddt_median": median(eb_plddt),
        "rmsd_all_76": rmsd_all,
        "n_all": n_all,
        "rmsd_eb_31": rmsd_eb,
        "n_eb": n_eb,
        "rmsd_dw_20": rmsd_dw,
        "n_dw": n_dw,
    }


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--antigen_data_json",
        type=Path,
        default=base_dir / "05_af3" / "msa" / "cidra1-4-hb3var03-hb3__antigen" / "cidra1-4-hb3var03-hb3__antigen_data.json",
    )
    ap.add_argument("--target_fasta", type=Path, default=base_dir / "inputs" / "target_cidra1_4.fasta")
    ap.add_argument("--residue_map", type=Path, default=base_dir / "inputs" / "residue_map.json")
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--fold_dir", type=Path, default=None, help="Optional Stage 3a fold output directory")
    ap.add_argument("--plddt_gate", type=float, default=75.0)
    ap.add_argument("--rmsd_gate", type=float, default=2.0)
    args = ap.parse_args()

    if not args.antigen_data_json.exists():
        raise SystemExit(f"Missing {args.antigen_data_json}")

    _, target_seq = read_single_fasta(args.target_fasta)
    job = json.loads(args.antigen_data_json.read_text())
    seqs = job.get("sequences", [])
    if len(seqs) != 1 or "protein" not in seqs[0]:
        raise SystemExit(f"Expected 1 protein chain in {args.antigen_data_json}")

    prot = seqs[0]["protein"]
    if prot.get("sequence") != target_seq:
        raise SystemExit("Chain A sequence in data JSON does not match target_cidra1_4.fasta")

    unpaired_d = msa_depth(prot.get("unpairedMsa"))
    paired_d = msa_depth(prot.get("pairedMsa"))
    templates = prot.get("templates") or []

    print(f"Stage 3a MSA Check: {args.antigen_data_json}")
    print(f"  Sequence length : {len(prot['sequence'])} aa (verified against {args.target_fasta.name})")
    print(f"  unpairedMsa depth: {unpaired_d}")
    print(f"  pairedMsa depth  : {paired_d}")
    print(f"  templates count  : {len(templates)}")
    for idx, tpl in enumerate(templates[:10]):
        mmcif = tpl.get("mmcif", "")
        pdb_id = ""
        for line in mmcif.splitlines():
            if line.startswith("data_"):
                pdb_id = line[5:].strip()
                break
        q_idx = tpl.get("queryIndices") or []
        print(f"    template[{idx}]: id={pdb_id or '?'} mapped_query_res={len(q_idx)}")

    if unpaired_d <= 1:
        raise SystemExit("FAIL: unpairedMsa has <= 1 sequence; homolog search did not populate the MSA.")

    if args.fold_dir is None:
        return

    if not args.fold_dir.exists():
        raise SystemExit(f"Missing fold_dir: {args.fold_dir}")

    res_map = json.loads(args.residue_map.read_text())
    vdl_atoms = parse_pdb_atoms(args.crystal_pdb, chains={"C"})
    vdl_ca, _ = extract_ca_and_plddt(vdl_atoms, "C")

    top_cifs = sorted(args.fold_dir.glob("*_model.cif"))
    sample_cifs = sorted(args.fold_dir.glob("seed-*_sample-*/model.cif"))
    if not top_cifs and not sample_cifs:
        raise SystemExit(f"No model CIF files found in {args.fold_dir}")

    print(f"\nStage 3a Antigen Fold QC: {args.fold_dir}")
    if top_cifs:
        top_m = summarize_fold_model(top_cifs[0], vdl_ca, res_map)
        print(
            f"  TOP MODEL ({top_cifs[0].name}): "
            f"ChainA med_pLDDT={top_m['plddt_median']:.1f} (mean {top_m['plddt_mean']:.1f}), "
            f"EB/EBS(648-678) med_pLDDT={top_m['eb_plddt_median']:.1f}, "
            f"CA-RMSD_all76={top_m['rmsd_all_76']:.2f} A, "
            f"CA-RMSD_EB31={top_m['rmsd_eb_31']:.2f} A, "
            f"CA-RMSD_651-670={top_m['rmsd_dw_20']:.2f} A"
        )
        passed = top_m["eb_plddt_median"] >= args.plddt_gate and top_m["rmsd_eb_31"] <= args.rmsd_gate
        if passed:
            print(
                f"  QC GATE: PASS (EB/EBS median pLDDT {top_m['eb_plddt_median']:.1f} >= {args.plddt_gate} "
                f"and CA-RMSD {top_m['rmsd_eb_31']:.2f} <= {args.rmsd_gate} A). Proceed to Stage 3b."
            )
        else:
            print(
                f"  QC GATE: FAIL (EB/EBS median pLDDT {top_m['eb_plddt_median']:.1f} vs {args.plddt_gate}, "
                f"CA-RMSD {top_m['rmsd_eb_31']:.2f} vs {args.rmsd_gate} A). "
                "Consider supplying a cleaned 8VDL Chain C mmCIF template before Stage 3b."
            )

    for scif in sample_cifs:
        m = summarize_fold_model(scif, vdl_ca, res_map)
        print(
            f"  {scif.parent.name:18s}: med_pLDDT={m['plddt_median']:5.1f}  "
            f"EB_pLDDT={m['eb_plddt_median']:5.1f}  "
            f"RMSD_all76={m['rmsd_all_76']:5.2f}  RMSD_EB31={m['rmsd_eb_31']:5.2f}"
        )


if __name__ == "__main__":
    main()
