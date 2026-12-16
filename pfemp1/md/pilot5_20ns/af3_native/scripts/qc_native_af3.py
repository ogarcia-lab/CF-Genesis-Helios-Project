#!/usr/bin/env python3
"""QC all 15 AF3 samples for System 5 (HB3VAR03 1-719 NTS-DBLalpha-CIDRalpha1.4 + DP4_15715)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

pfemp1_dir = Path(__file__).resolve().parent.parent.parent.parent.parent
sys.path.insert(0, str(pfemp1_dir / "af3_callouts38_8vdl" / "scripts"))
import struct_utils  # noqa: E402


def _min_dist_res(a_map: dict[int, list[tuple[str, tuple[float, float, float], float]]], b_map: dict[int, list[tuple[str, tuple[float, float, float], float]]], ra: int) -> float:
    apts = [xyz for _, xyz, _ in a_map[ra]]
    best = math.inf
    for alist in b_map.values():
        for _, bxyz, _ in alist:
            for axyz in apts:
                d = math.dist(axyz, bxyz)
                if d < best:
                    best = d
    return best


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--out_dir",
        type=Path,
        default=base_dir / "05_af3" / "outputs" / "complex" / "dp4-15715__hb3var03-1-719",
    )
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--qc_csv", type=Path, default=base_dir.parent / "06_metrics" / "native_af3_qc.csv")
    args = ap.parse_args()

    if not args.out_dir.exists():
        raise SystemExit(f"Missing AF3 output directory: {args.out_dir}")

    crys = struct_utils.parse_pdb_atoms(args.crystal_pdb, chains={"C"})
    crys_eb_ca = {r: ca for r, ca in struct_utils.extract_ca_and_plddt(crys, "C")[0].items() if 648 <= r <= 678}

    model_cifs = sorted(args.out_dir.glob("seed-*_sample-*/model.cif"))
    if not model_cifs:
        model_cifs = sorted(args.out_dir.glob("*_model.cif"))
    if not model_cifs:
        raise SystemExit(f"No model CIFs found in {args.out_dir}")

    rows: list[dict[str, object]] = []
    for cif in model_cifs:
        sample_dir = cif.parent
        conf_file = sample_dir / "summary_confidences.json"
        if not conf_file.exists():
            conf_file = args.out_dir / f"{args.out_dir.name}_summary_confidences.json"
        conf = json.loads(conf_file.read_text()) if conf_file.exists() else {}

        atoms = struct_utils.parse_cif_atoms(cif)
        ca_a, plddt_a = struct_utils.extract_ca_and_plddt(atoms, "A")
        ca_b, plddt_b = struct_utils.extract_ca_and_plddt(atoms, "B")

        common = sorted(set(crys_eb_ca) & set(ca_a))
        _, _, eb_rmsd = struct_utils.kabsch_align([ca_a[r] for r in common], [crys_eb_ca[r] for r in common])

        d652 = _min_dist_res(atoms["A"], atoms["B"], 652)
        f655 = _min_dist_res(atoms["A"], atoms["B"], 655)
        f656 = _min_dist_res(atoms["A"], atoms["B"], 656)
        e666 = _min_dist_res(atoms["A"], atoms["B"], 666)

        # K73-D652 salt bridge distance
        d652_o = [xyz for an, xyz, _ in atoms["A"][652] if an in ("OD1", "OD2")]
        k73_n = [xyz for an, xyz, _ in atoms["B"][73] if an == "NZ"]
        k73_d652 = min((math.dist(a, b) for a in d652_o for b in k73_n), default=math.inf)

        # Check NTS-DBLalpha (1-467) heavy-atom contacts (< 4.5 A) and clashes (< 2.5 A) with Chain B
        b_pts = [xyz for al in atoms["B"].values() for _, xyz, _ in al]
        grid_b = struct_utils.SpatialGrid(b_pts, cell_size=4.5)
        nts_contacts = sum(
            1
            for r in range(1, 468)
            if r in atoms["A"] and any(grid_b.has_within(xyz, 4.5) for _, xyz, _ in atoms["A"][r])
        )
        nts_clashes = sum(
            1
            for r in range(1, 468)
            if r in atoms["A"]
            for _, xyz, _ in atoms["A"][r]
            if grid_b.has_within(xyz, 2.5)
        )

        # Check inter-chain SG-SG distance
        sgs_a = [(r, xyz) for r, al in atoms["A"].items() for an, xyz, _ in al if an == "SG"]
        sgs_b = [(r, xyz) for r, al in atoms["B"].items() for an, xyz, _ in al if an == "SG"]
        min_ab_sg = min((math.dist(x1, x2) for _, x1 in sgs_a for _, x2 in sgs_b), default=math.inf)

        rows.append(
            {
                "sample": sample_dir.name,
                "iptm": round(float(conf.get("iptm", 0.0)), 3),
                "ranking_score": round(float(conf.get("ranking_score", 0.0)), 3),
                "eb_ebs_plddt_med": round(struct_utils.median([plddt_a[r] for r in range(648, 679)]), 2),
                "dbla_plddt_med": round(struct_utils.median([plddt_a[r] for r in range(1, 468) if r in plddt_a]), 2),
                "binder_plddt_med": round(struct_utils.median(list(plddt_b.values())), 2),
                "eb_ebs_rmsd_vs_8vdl": round(eb_rmsd, 2),
                "d652_min": round(d652, 2),
                "f655_min": round(f655, 2),
                "f656_min": round(f656, 2),
                "e666_min": round(e666, 2),
                "k73_d652_dist": round(k73_d652, 2),
                "nts_dbla_contact_res": nts_contacts,
                "nts_dbla_clash_atoms_2_5A": nts_clashes,
                "min_interchain_sg_dist": round(min_ab_sg, 2),
            }
        )

    args.qc_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.qc_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"QC'd {len(rows)} samples -> {args.qc_csv}")
    for r in rows[:5]:
        print(" ", r)


if __name__ == "__main__":
    main()
