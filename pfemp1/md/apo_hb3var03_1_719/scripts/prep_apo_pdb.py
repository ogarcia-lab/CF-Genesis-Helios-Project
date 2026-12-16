#!/usr/bin/env python3
"""Prepare single-chain apo PfEMP1 HB3VAR03 (1-719) mmCIFs for GROMACS pdb2gmx.

Pure Python 3 standard library. Strips any bound minibinder chain, keeps Chain A
(HB3VAR03 residues 1-719), adjusts the 16 verified intramolecular disulfides into
GROMACS specbond.dat range (2.03 A), verifies no non-disulfide SG-SG pair lies
below 2.60 A, and verifies the resulting single-chain GROMACS topology.
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

# 16 verified intramolecular disulfides in HB3VAR03 NTS-DBLalpha-CIDRalpha1.4 (1-719):
# 13 pairs resolved in cryo-EM 8C3Y plus 3 pairs in loops unresolved in 8C3Y:
# (72, 257) in NTS-DBLalpha and (470, 489), (474, 479) in the 468-501 linker.
EXPECTED_APO_DISULFIDES: tuple[tuple[int, int], ...] = (
    (72, 257),
    (93, 136),
    (109, 127),
    (182, 281),
    (310, 435),
    (324, 359),
    (333, 356),
    (340, 467),
    (363, 464),
    (470, 489),
    (474, 479),
    (526, 614),
    (542, 553),
    (596, 608),
    (605, 719),
    (612, 710),
)

Point3 = tuple[float, float, float]


def _sub(a: Point3, b: Point3) -> Point3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Point3, b: Point3) -> Point3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _scale(a: Point3, s: float) -> Point3:
    return (a[0] * s, a[1] * s, a[2] * s)


def _norm(a: Point3) -> Point3:
    length = math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    if length < 1e-12:
        raise ValueError("Zero-length vector during disulfide adjustment")
    return (a[0] / length, a[1] / length, a[2] / length)


def parse_cif_heavy_atoms(
    cif_path: Path,
) -> dict[str, dict[int, tuple[str, list[dict[str, object]]]]]:
    """Parse heavy ATOM records into {chain: {resseq: (resname, [atom_dict, ...])}}."""
    cols: dict[str, int] = {}
    in_loop = False
    in_data = False
    out: dict[str, dict[int, tuple[str, list[dict[str, object]]]]] = {}

    for line in cif_path.read_text().splitlines():
        if line.startswith("_atom_site."):
            if not in_loop:
                in_loop = True
                cols = {}
            cols[line.strip().split(".", 1)[1].split()[0]] = len(cols)
            continue
        if in_loop and not in_data:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            in_data = True
        if in_data:
            if line.startswith("#") or line.startswith("_") or line.startswith("loop_"):
                break
            fields = line.split()
            if len(fields) <= cols.get("Cartn_z", 0):
                continue
            if fields[cols["group_PDB"]] != "ATOM":
                continue
            elem = fields[cols["type_symbol"]] if "type_symbol" in cols else ""
            atom_name = fields[cols["label_atom_id"]].strip('"')
            if elem == "H" or (not elem and atom_name.lstrip("0123456789").startswith("H")):
                continue
            alt_id = fields[cols["label_alt_id"]] if "label_alt_id" in cols else "."
            if alt_id not in (".", "?", "A"):
                continue
            cid = fields[cols["auth_asym_id"]] if "auth_asym_id" in cols else fields[cols["label_asym_id"]]
            rid_s = fields[cols["auth_seq_id"]] if "auth_seq_id" in cols else fields[cols["label_seq_id"]]
            rid = int(rid_s)
            resname = fields[cols["auth_comp_id"]] if "auth_comp_id" in cols else fields[cols["label_comp_id"]]
            xyz: Point3 = (
                float(fields[cols["Cartn_x"]]),
                float(fields[cols["Cartn_y"]]),
                float(fields[cols["Cartn_z"]]),
            )
            bfac = float(fields[cols["B_iso_or_equiv"]]) if "B_iso_or_equiv" in cols else 0.0
            elem_clean = elem if elem and elem not in (".", "?") else atom_name[0]
            chain_dict = out.setdefault(cid, {})
            if rid not in chain_dict:
                chain_dict[rid] = (resname, [])
            chain_dict[rid][1].append(
                {
                    "name": atom_name,
                    "elem": elem_clean,
                    "xyz": xyz,
                    "bfac": bfac,
                }
            )
    return out


def prepare_apo_disulfides(
    chain_a: dict[int, tuple[str, list[dict[str, object]]]],
    target_ss_dist: float = 2.03,
    nonbonded_cutoff: float = 2.60,
) -> list[str]:
    """Verify and repair the 16 HB3VAR03 disulfides so pdb2gmx links them cleanly."""
    if len(chain_a) != 719 or sorted(chain_a.keys()) != list(range(1, 720)):
        raise SystemExit(
            f"Expected contiguous Chain A residues 1..719 (719 aa), found count={len(chain_a)} "
            f"min={min(chain_a) if chain_a else None} max={max(chain_a) if chain_a else None}"
        )

    cys_atoms: dict[int, dict[str, dict[str, object]]] = {}
    for rid, (resname, alist) in sorted(chain_a.items()):
        by_name = {str(atom["name"]): atom for atom in alist}
        if "SG" in by_name:
            cys_atoms[rid] = by_name

    if len(cys_atoms) != 32:
        raise SystemExit(f"Expected 32 Chain A cysteines with SG, found {len(cys_atoms)}")

    logs: list[str] = []
    intended_set: set[tuple[int, int]] = set()
    for r1, r2 in EXPECTED_APO_DISULFIDES:
        pair = (min(r1, r2), max(r1, r2))
        intended_set.add(pair)
        if r1 not in cys_atoms or r2 not in cys_atoms:
            raise SystemExit(f"Missing expected disulfide cysteine A{r1} or A{r2}")
        p1: Point3 = cys_atoms[r1]["SG"]["xyz"]  # type: ignore[assignment]
        p2: Point3 = cys_atoms[r2]["SG"]["xyz"]  # type: ignore[assignment]
        dist_a = math.dist(p1, p2)
        if dist_a >= 2.40:
            raise SystemExit(
                f"Expected disulfide A{r1}-A{r2} is {dist_a:.2f} A (>= 2.40 A) in input CIF"
            )
        if not (1.90 <= dist_a <= 2.12):
            mid = _scale(_add(p1, p2), 0.5)
            unit = _norm(_sub(p2, p1))
            half = 0.5 * target_ss_dist
            cys_atoms[r1]["SG"]["xyz"] = _sub(mid, _scale(unit, half))
            cys_atoms[r2]["SG"]["xyz"] = _add(mid, _scale(unit, half))
            logs.append(f"adjusted disulfide A{r1}-A{r2} SG-SG {dist_a:.2f} -> {target_ss_dist:.2f} A")
        else:
            logs.append(f"kept disulfide A{r1}-A{r2} SG-SG at {dist_a:.2f} A")

    all_cys = sorted(cys_atoms.keys())
    for i in range(len(all_cys)):
        for j in range(i + 1, len(all_cys)):
            r1, r2 = all_cys[i], all_cys[j]
            d = math.dist(cys_atoms[r1]["SG"]["xyz"], cys_atoms[r2]["SG"]["xyz"])  # type: ignore[arg-type]
            if (r1, r2) in intended_set:
                if not (1.88 <= d <= 2.15):
                    raise SystemExit(f"Intended disulfide A{r1}-A{r2} out of range: {d:.2f} A")
            elif d < nonbonded_cutoff:
                raise SystemExit(
                    f"Unexpected close non-bonded SG-SG pair A{r1}-A{r2}: {d:.2f} A (< {nonbonded_cutoff:.2f} A)"
                )

    for rid, atoms in sorted(cys_atoms.items()):
        if "CB" not in atoms:
            raise SystemExit(f"Missing CB atom on CYS A{rid}")
        cb_sg = math.dist(atoms["CB"]["xyz"], atoms["SG"]["xyz"])  # type: ignore[arg-type]
        if not (1.65 <= cb_sg <= 2.00):
            raise SystemExit(f"CYS A{rid} CB-SG bond distorted after adjustment: {cb_sg:.2f} A")

    return logs


def write_single_chain_pdb(
    chain_a: dict[int, tuple[str, list[dict[str, object]]]],
    out_pdb: Path,
) -> int:
    """Write single-chain A (HB3VAR03 1-719) in standard PDB format."""
    lines: list[str] = []
    serial = 1
    last_res = ("", 0)
    for rid in sorted(chain_a.keys()):
        resname, alist = chain_a[rid]
        last_res = (resname, rid)
        for atom in alist:
            aname = str(atom["name"])
            aname_fmt = f"{aname:<4}" if len(aname) == 4 else f" {aname:<3}"
            x, y, z = atom["xyz"]  # type: ignore[misc]
            bfac = float(atom["bfac"])  # type: ignore[arg-type]
            elem = str(atom["elem"]).upper()
            lines.append(
                f"ATOM  {serial:5d} {aname_fmt:4s} {resname:>3s} A{rid:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfac:6.2f}          {elem:>2s}\n"
            )
            serial += 1
    lines.append(f"TER   {serial:5d}      {last_res[0]:>3s} A{last_res[1]:4d}\n")
    lines.append("END\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(lines))
    return len(chain_a)


def _extract_sg_bond_pairs(itp_or_top: Path) -> list[tuple[int, int]]:
    """Extract sorted (min_resid, max_resid) SG-SG covalent bonds from a GROMACS .top or .itp."""
    sg_atom_to_resid: dict[int, int] = {}
    pairs: set[tuple[int, int]] = set()
    section = ""
    in_protein_mol = False
    has_moleculetype = False

    text = itp_or_top.read_text()
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        m = re.match(r"^\[\s*([^\]]+?)\s*\]$", line)
        if m:
            section = m.group(1).strip().lower()
            continue
        parts = line.split()
        if section == "moleculetype":
            has_moleculetype = True
            in_protein_mol = parts[0].lower().startswith("protein")
            continue
        if has_moleculetype and not in_protein_mol:
            if section in ("system", "molecules"):
                break
            continue
        if section == "atoms" and len(parts) >= 5 and parts[4] == "SG":
            sg_atom_to_resid[int(parts[0])] = int(parts[2])
        elif section == "bonds" and len(parts) >= 2:
            a1 = int(parts[0])
            a2 = int(parts[1])
            if a1 in sg_atom_to_resid and a2 in sg_atom_to_resid:
                r1 = sg_atom_to_resid[a1]
                r2 = sg_atom_to_resid[a2]
                pairs.add((min(r1, r2), max(r1, r2)))
    return sorted(pairs)


def verify_topology_dir(top_dir: Path) -> None:
    """Verify pdb2gmx single-chain topology contains the exact 16 HB3VAR03 disulfides."""
    top_file = top_dir / "topol.top"
    if not top_file.exists():
        raise SystemExit(f"Missing topology file: {top_file}")
    top_txt = top_file.read_text()
    if "[ intermolecular_interactions ]" in top_txt:
        raise SystemExit(f"Unexpected [ intermolecular_interactions ] in {top_file}")

    itp_a = top_dir / "topol_Protein_chain_A.itp"
    target_path = itp_a if itp_a.exists() else top_file
    found_pairs = _extract_sg_bond_pairs(target_path)
    expected = sorted(EXPECTED_APO_DISULFIDES)
    if found_pairs != expected:
        missing = sorted(set(expected) - set(found_pairs))
        extra = sorted(set(found_pairs) - set(expected))
        raise SystemExit(
            f"Disulfide mismatch in {target_path}: found {len(found_pairs)} pairs {found_pairs}, "
            f"missing={missing}, extra={extra}"
        )
    print(
        f"Verified GROMACS disulfides in {target_path}: {len(found_pairs)} SG-SG bonds {found_pairs}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prep", help="Strip Chain B, repair disulfides, write single-chain PDB")
    p_prep.add_argument("--cif", type=Path, required=True)
    p_prep.add_argument("--out_pdb", type=Path, required=True)

    p_ver = sub.add_parser("verify_topol", help="Verify exact 16 disulfide pairs in pdb2gmx topology")
    p_ver.add_argument("--top_dir", type=Path, required=True)

    args = ap.parse_args()
    if args.cmd == "prep":
        if not args.cif.exists():
            raise SystemExit(f"Missing input CIF: {args.cif}")
        chains = parse_cif_heavy_atoms(args.cif)
        if "A" not in chains:
            raise SystemExit(f"Missing Chain A in {args.cif}; found {sorted(chains.keys())}")
        stripped = [k for k in sorted(chains.keys()) if k != "A"]
        chain_a = chains["A"]
        logs = prepare_apo_disulfides(chain_a)
        n_res = write_single_chain_pdb(chain_a, args.out_pdb)
        print(
            f"Wrote {args.out_pdb} (Chain A={n_res} residues, stripped={stripped}, "
            f"disulfides={len(EXPECTED_APO_DISULFIDES)})"
        )
        for msg in logs:
            print(f"  {msg}")
    elif args.cmd == "verify_topol":
        verify_topology_dir(args.top_dir)


if __name__ == "__main__":
    main()
