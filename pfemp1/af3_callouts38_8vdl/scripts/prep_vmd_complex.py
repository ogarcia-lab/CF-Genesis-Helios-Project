#!/usr/bin/env python3
"""Align an AF3 complex model CIF onto crystal 8VDL Chain C and write a clean PDB for VMD."""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from struct_utils import (
    apply_transform,
    ca_rmsd_paired,
    extract_ca_and_plddt,
    extract_heavy_by_res,
    min_heavy_dist,
    parse_cif_atoms,
    parse_pdb_atoms,
)

_ID_CLEAN = re.compile(r"[^a-z0-9]+")


def sanitize_id(raw: str) -> str:
    return _ID_CLEAN.sub("-", raw.strip().lower()).strip("-")


def parse_cif_atom_rows(cif_path: Path) -> list[dict[str, str]]:
    """Parse _atom_site rows preserving residue name, atom name, element, and B-factor."""
    lines = cif_path.read_text().splitlines()
    cols: list[str] = []
    rows: list[dict[str, str]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            names: list[str] = []
            while j < len(lines) and lines[j].lstrip().startswith("_"):
                names.append(lines[j].strip())
                j += 1
            if names and names[0].startswith("_atom_site."):
                cols = [n.split(".", 1)[1] for n in names]
                while j < len(lines):
                    s = lines[j].strip()
                    if not s or s.startswith(("#", "loop_", "_", "data_")):
                        break
                    parts = s.split()
                    if len(parts) >= len(cols):
                        rows.append(dict(zip(cols, parts)))
                    j += 1
                break
            i = j
            continue
        i += 1
    if not rows:
        raise SystemExit(f"No _atom_site rows parsed from {cif_path}")
    return rows


def format_pdb_atom(
    serial: int,
    atom_name: str,
    res_name: str,
    chain_id: str,
    res_seq: int,
    x: float,
    y: float,
    z: float,
    occ: float,
    bfac: float,
    elem: str,
) -> str:
    aname = f" {atom_name:<3s}" if len(atom_name) < 4 else atom_name[:4]
    return (
        f"ATOM  {serial:5d} {aname} {res_name:>3s} {chain_id:1s}{res_seq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem:>2s}"
    )


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent
    repo_dir = pfemp1_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--design", default="DP4_15527", help="Design ID (e.g. DP4_15527)")
    ap.add_argument("--all", action="store_true", help="Align all 38 designs found in inputs/binders.csv")
    ap.add_argument("--target_id", default="cidra1-4-hb3var03-hb3")
    ap.add_argument("--cif_dir", type=Path, default=repo_dir / "_inbox" / "callouts38_8vdl_top_cifs")
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--residue_map", type=Path, default=base_dir / "inputs" / "residue_map.json")
    ap.add_argument("--out_dir", type=Path, default=repo_dir / "_inbox" / "callouts38_8vdl_vmd")
    ap.add_argument("--contact_cutoff", type=float, default=4.5)
    args = ap.parse_args()

    res_map = json.loads(args.residue_map.read_text())
    vdl_atoms = parse_pdb_atoms(args.crystal_pdb, chains={"C"})
    vdl_ca, _ = extract_ca_and_plddt(vdl_atoms, "C")
    eb_pairs = list(zip(res_map["eb_ebs_motif"]["af3_resnums"], res_map["eb_ebs_motif"]["vdl_resnums"]))

    if args.all:
        import csv
        binders_csv = base_dir / "inputs" / "binders.csv"
        designs = [r["binder_id"] for r in csv.DictReader(binders_csv.open(newline=""))]
    else:
        designs = [args.design]

    args.out_dir.mkdir(parents=True, exist_ok=True)

    for design in designs:
        pred_id = f"{sanitize_id(design)}__{args.target_id}"
        cif_path = args.cif_dir / f"{pred_id}_model.cif"
        if not cif_path.exists():
            alt = args.cif_dir / pred_id / f"{pred_id}_model.cif"
            if alt.exists():
                cif_path = alt
            else:
                raise SystemExit(f"CIF not found: {cif_path}")

        cif_atoms = parse_cif_atoms(cif_path, chains={"A", "B"})
        ca_a, _ = extract_ca_and_plddt(cif_atoms, "A")
        heavy_a = extract_heavy_by_res(cif_atoms, "A")
        heavy_b = extract_heavy_by_res(cif_atoms, "B")

        r_eb, t_eb, rmsd_eb, n_eb = ca_rmsd_paired(ca_a, vdl_ca, eb_pairs)

        rows = parse_cif_atom_rows(cif_path)
        first_model = rows[0].get("pdbx_PDB_model_num", "1")
        coords = [(float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])) for r in rows]
        tx_coords = apply_transform(coords, r_eb, t_eb)

        out_lines: list[str] = [
            f"REMARK   1 AF3 complex {pred_id} aligned to 8VDL Chain C over EB/EBS 648-678 ({n_eb} CA, RMSD={rmsd_eb:.3f} A)"
        ]
        serial = 0
        prev_chain = None
        b_resnames: dict[int, str] = {}
        for row, (x, y, z) in zip(rows, tx_coords):
            if row.get("pdbx_PDB_model_num", first_model) != first_model:
                continue
            if row.get("group_PDB", "ATOM") != "ATOM":
                continue
            chain_id = row.get("auth_asym_id") or row["label_asym_id"]
            res_seq = int(row.get("auth_seq_id") or row["label_seq_id"])
            res_name = row.get("auth_comp_id") or row["label_comp_id"]
            atom_name = row.get("auth_atom_id") or row["label_atom_id"]
            elem = row.get("type_symbol", atom_name[:1])
            if elem == "H":
                continue
            if chain_id == "B":
                b_resnames[res_seq] = res_name
            occ = float(row.get("occupancy", "1.00"))
            bfac = float(row.get("B_iso_or_equiv", "0.00"))
            if prev_chain is not None and chain_id != prev_chain:
                out_lines.append("TER")
            prev_chain = chain_id
            serial += 1
            out_lines.append(format_pdb_atom(serial, atom_name, res_name, chain_id, res_seq, x, y, z, occ, bfac, elem))
        out_lines.append("TER")
        out_lines.append("END")

        out_pdb = args.out_dir / f"{design}_aligned8vdl.pdb"
        out_pdb.write_text("\n".join(out_lines) + "\n")

        if not args.all:
            print(f"Aligned {cif_path.name} -> {out_pdb} (EB/EBS CA-RMSD={rmsd_eb:.3f} A)")
            triad = [("F655", 188), ("F656", 189), ("E666", 199)]
            for label, a_res in triad:
                pts_a = heavy_a.get(a_res, [])
                all_b = [pt for pts in heavy_b.values() for pt in pts]
                d_min = min_heavy_dist(pts_a, all_b)
                contacts = []
                for b_res in sorted(heavy_b):
                    d = min_heavy_dist(pts_a, heavy_b[b_res])
                    if d < args.contact_cutoff:
                        contacts.append((b_res, b_resnames.get(b_res, "?"), round(d, 2)))
                contacts.sort(key=lambda item: item[2])
                c_str = ", ".join(f"{rn}{br} ({d:.2f} A)" for br, rn, d in contacts) if contacts else "none"
                print(f"  {label} (Chain A:{a_res}) min_dist={d_min:.2f} A | Chain B contacts (<{args.contact_cutoff:.1f} A): {c_str}")

    if args.all:
        print(f"Aligned all {len(designs)} complexes -> {args.out_dir}")


if __name__ == "__main__":
    main()
