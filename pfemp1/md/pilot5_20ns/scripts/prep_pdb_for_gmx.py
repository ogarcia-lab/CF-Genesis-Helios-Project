#!/usr/bin/env python3
"""Prepare two-chain AF3 mmCIF complexes for GROMACS pdb2gmx with verified disulfide geometry.

Pure Python 3 standard library. Handles two critical GROMACS pdb2gmx failure modes:
1. Over-short core disulfides (< 1.80 A, such as C605-C719 at 1.79 A in DP4_15715) that fall
   below GROMACS specbond.dat (0.20 nm +/- 10%) and fail to link cleanly.
2. Artificial close SG-SG pairs (< 2.60 A) involving disordered N-terminal cysteines or
   minibinder free thiols (such as Chain A Cys3 - Chain B Cys102 at 2.02 A in DP4_15527).
"""

from __future__ import annotations

import argparse
import math
import re
from pathlib import Path

# Verified native CIDRalpha1.4 core disulfides from crystal 4V3D and cryo-EM 8C3Y.
# Indexed in 1-based AF3 Chain A (offset -467 from HB3VAR03: 526-614, 542-553, 596-608, 605-719, 612-710).
PEPSEQ_CORE_DISULFIDES: tuple[tuple[int, int], ...] = (
    (59, 147),
    (75, 86),
    (129, 141),
    (138, 252),
    (145, 243),
)

NATIVE_CORE_DISULFIDES_HB3: tuple[tuple[int, int], ...] = tuple(
    (a + 467, b + 467) for a, b in PEPSEQ_CORE_DISULFIDES
)

Point3 = tuple[float, float, float]


def _dist(a: Point3, b: Point3) -> float:
    return math.dist(a, b)


def _sub(a: Point3, b: Point3) -> Point3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a: Point3, b: Point3) -> Point3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def _scale(a: Point3, s: float) -> Point3:
    return (a[0] * s, a[1] * s, a[2] * s)


def _norm(a: Point3) -> Point3:
    l = math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    if l < 1e-12:
        raise ValueError("Zero-length vector in geometry adjustment")
    return (a[0] / l, a[1] / l, a[2] / l)


def _rodrigues_rotate_point(pt: Point3, origin: Point3, axis_unit: Point3, theta_rad: float) -> Point3:
    """Rotate `pt` rigidly around ray `(origin, axis_unit)` by `theta_rad`."""
    vx, vy, vz = _sub(pt, origin)
    kx, ky, kz = axis_unit
    cos_t = math.cos(theta_rad)
    sin_t = math.sin(theta_rad)
    dot = kx * vx + ky * vy + kz * vz
    cx = ky * vz - kz * vy
    cy = kz * vx - kx * vz
    cz = kx * vy - ky * vx
    rx = vx * cos_t + cx * sin_t + kx * dot * (1.0 - cos_t)
    ry = vy * cos_t + cy * sin_t + ky * dot * (1.0 - cos_t)
    rz = vz * cos_t + cz * sin_t + kz * dot * (1.0 - cos_t)
    return (origin[0] + rx, origin[1] + ry, origin[2] + rz)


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
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            in_data = True
        if in_data:
            if line.startswith("#") or line.startswith("_") or line.startswith("loop_"):
                break
            f = line.split()
            if len(f) <= cols.get("Cartn_z", 0):
                continue
            if f[cols["group_PDB"]] != "ATOM":
                continue
            elem = f[cols["type_symbol"]] if "type_symbol" in cols else ""
            atom_name = f[cols["label_atom_id"]].strip('"')
            if elem == "H" or (not elem and atom_name.startswith("H")):
                continue
            alt_id = f[cols["label_alt_id"]] if "label_alt_id" in cols else "."
            if alt_id not in (".", "?", "A"):
                continue
            cid = f[cols["auth_asym_id"]] if "auth_asym_id" in cols else f[cols["label_asym_id"]]
            rid_s = f[cols["auth_seq_id"]] if "auth_seq_id" in cols else f[cols["label_seq_id"]]
            rid = int(rid_s)
            resname = f[cols["auth_comp_id"]] if "auth_comp_id" in cols else f[cols["label_comp_id"]]
            xyz: Point3 = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]]))
            bfac = float(f[cols["B_iso_or_equiv"]]) if "B_iso_or_equiv" in cols else 0.0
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


def _find_sg_records(
    chains: dict[str, dict[int, tuple[str, list[dict[str, object]]]]],
) -> dict[tuple[str, int], dict[str, dict[str, object]]]:
    """Return {(chain, resseq): {'CA': atom, 'CB': atom, 'SG': atom, 'N': atom}} for residues with SG."""
    cys_atoms: dict[tuple[str, int], dict[str, dict[str, object]]] = {}
    for ch, resmap in sorted(chains.items()):
        for rid, (resname, alist) in sorted(resmap.items()):
            by_name = {str(a["name"]): a for a in alist}
            if "SG" in by_name:
                cys_atoms[(ch, rid)] = by_name
    return cys_atoms


def _other_heavy_points(
    chains: dict[str, dict[int, tuple[str, list[dict[str, object]]]]],
    exclude_key: tuple[str, int],
) -> list[Point3]:
    pts: list[Point3] = []
    for ch, resmap in chains.items():
        for rid, (_, alist) in resmap.items():
            if (ch, rid) == exclude_key:
                continue
            for a in alist:
                pts.append(a["xyz"])  # type: ignore[arg-type]
    return pts


def _separate_nonbonded_sg_pair(
    chains: dict[str, dict[int, tuple[str, list[dict[str, object]]]]],
    cys_atoms: dict[tuple[str, int], dict[str, dict[str, object]]],
    k1: tuple[str, int],
    k2: tuple[str, int],
    bonded_keys: set[tuple[str, int]],
    min_sep: float = 2.70,
) -> str:
    """Separate a non-disulfide close SG-SG pair using rigid chi2/chi1 rotation first."""
    # Prefer rotating a residue that is not part of a bonded disulfide, and prefer Chain B or overhang.
    candidates: list[tuple[str, int]] = []
    for k in (k2, k1):
        if k not in bonded_keys:
            candidates.append(k)
    if not candidates:
        raise ValueError(f"Close non-disulfide contact between already-bonded disulfides {k1} and {k2}")

    sg1: Point3 = cys_atoms[k1]["SG"]["xyz"]  # type: ignore[assignment]
    sg2: Point3 = cys_atoms[k2]["SG"]["xyz"]  # type: ignore[assignment]
    orig_d = _dist(sg1, sg2)

    for mover in candidates:
        partner = k1 if mover == k2 else k2
        partner_sg: Point3 = cys_atoms[partner]["SG"]["xyz"]  # type: ignore[assignment]
        atoms = cys_atoms[mover]
        other_pts = _other_heavy_points(chains, mover)
        all_other_sgs = [
            v["SG"]["xyz"] for ok, v in cys_atoms.items() if ok != mover  # type: ignore[misc]
        ]

        # 1. Rigid chi2 scan around CA -> CB preserves CB-SG length and CA-CB-SG angle exactly.
        if "CA" in atoms and "CB" in atoms:
            ca_xyz: Point3 = atoms["CA"]["xyz"]  # type: ignore[assignment]
            cb_xyz: Point3 = atoms["CB"]["xyz"]  # type: ignore[assignment]
            sg_xyz: Point3 = atoms["SG"]["xyz"]  # type: ignore[assignment]
            axis = _norm(_sub(cb_xyz, ca_xyz))
            best_pt: Point3 | None = None
            best_score = -1.0
            for deg in range(10, 360, 10):
                cand_sg = _rodrigues_rotate_point(sg_xyz, cb_xyz, axis, math.radians(deg))
                d_partner = _dist(cand_sg, partner_sg)
                if d_partner < min_sep:
                    continue
                d_min_sg = min(_dist(cand_sg, s) for s in all_other_sgs)  # type: ignore[arg-type]
                if d_min_sg < min_sep:
                    continue
                d_min_heavy = min(_dist(cand_sg, p) for p in other_pts)
                if d_min_heavy >= 2.30 and d_min_sg > best_score:
                    best_score = d_min_sg
                    best_pt = cand_sg
            if best_pt is not None:
                atoms["SG"]["xyz"] = best_pt
                new_d = _dist(best_pt, partner_sg)
                cb_sg = _dist(cb_xyz, best_pt)
                return (
                    f"chi2 rotated {mover[0]}{mover[1]}-SG away from {partner[0]}{partner[1]} "
                    f"({orig_d:.2f} -> {new_d:.2f} A; CB-SG={cb_sg:.2f} A)"
                )

        # 2. Rigid chi1 scan around N -> CA rotating both CB and SG together.
        if "N" in atoms and "CA" in atoms and "CB" in atoms:
            n_xyz: Point3 = atoms["N"]["xyz"]  # type: ignore[assignment]
            ca_xyz = atoms["CA"]["xyz"]  # type: ignore[assignment]
            cb_xyz = atoms["CB"]["xyz"]  # type: ignore[assignment]
            sg_xyz = atoms["SG"]["xyz"]  # type: ignore[assignment]
            axis = _norm(_sub(ca_xyz, n_xyz))
            best_pair: tuple[Point3, Point3] | None = None
            best_score = -1.0
            for deg in range(10, 360, 10):
                cand_cb = _rodrigues_rotate_point(cb_xyz, ca_xyz, axis, math.radians(deg))
                cand_sg = _rodrigues_rotate_point(sg_xyz, ca_xyz, axis, math.radians(deg))
                if _dist(cand_sg, partner_sg) < min_sep:
                    continue
                d_min_sg = min(_dist(cand_sg, s) for s in all_other_sgs)  # type: ignore[arg-type]
                if d_min_sg < min_sep:
                    continue
                d_min_heavy = min(
                    min(_dist(cand_cb, p) for p in other_pts),
                    min(_dist(cand_sg, p) for p in other_pts),
                )
                if d_min_heavy >= 2.20 and d_min_sg > best_score:
                    best_score = d_min_sg
                    best_pair = (cand_cb, cand_sg)
            if best_pair is not None:
                atoms["CB"]["xyz"], atoms["SG"]["xyz"] = best_pair
                new_d = _dist(best_pair[1], partner_sg)
                cb_sg = _dist(best_pair[0], best_pair[1])
                return (
                    f"chi1 rotated {mover[0]}{mover[1]}-CB/SG away from {partner[0]}{partner[1]} "
                    f"({orig_d:.2f} -> {new_d:.2f} A; CB-SG={cb_sg:.2f} A)"
                )

    raise RuntimeError(
        f"Could not separate non-disulfide close pair {k1}--{k2} (d={orig_d:.2f} A) cleanly by chi1/chi2 rotation"
    )


def enforce_disulfides(
    chains: dict[str, dict[int, tuple[str, list[dict[str, object]]]]],
    mode: str,
    target_ss_dist: float = 2.03,
    nonbonded_cutoff: float = 2.60,
    nonbonded_target: float = 2.75,
) -> tuple[list[tuple[tuple[str, int], tuple[str, int]]], list[str]]:
    """Verify and repair SG-SG distances so pdb2gmx creates the exact intended disulfide set."""
    cys_atoms = _find_sg_records(chains)
    logs: list[str] = []

    if mode == "pepseq":
        intended: list[tuple[tuple[str, int], tuple[str, int]]] = [
            (("A", r1), ("A", r2)) for r1, r2 in PEPSEQ_CORE_DISULFIDES
        ]
    elif mode == "native":
        intended = []
        a_keys = sorted(k for k in cys_atoms if k[0] == "A")
        # Pair each Chain A Cys with its closest Chain A Cys within 2.40 A (greedy shortest-first).
        cand_pairs: list[tuple[float, tuple[str, int], tuple[str, int]]] = []
        for i in range(len(a_keys)):
            for j in range(i + 1, len(a_keys)):
                k1, k2 = a_keys[i], a_keys[j]
                d = _dist(cys_atoms[k1]["SG"]["xyz"], cys_atoms[k2]["SG"]["xyz"])  # type: ignore[arg-type]
                if d < 2.40:
                    cand_pairs.append((d, k1, k2))
        used: set[tuple[str, int]] = set()
        for d, k1, k2 in sorted(cand_pairs):
            if k1 in used or k2 in used:
                continue
            used.add(k1)
            used.add(k2)
            intended.append((k1, k2))
        intended_set = {tuple(sorted(p)) for p in intended}
        for r1, r2 in NATIVE_CORE_DISULFIDES_HB3:
            if (("A", r1), ("A", r2)) not in intended_set:
                raise RuntimeError(f"Expected native CIDR core disulfide A{r1}-A{r2} not formed (<2.40 A) in native CIF")
    else:
        raise ValueError(f"Unknown disulfide mode: {mode}")

    # 1. Adjust intended disulfide SG-SG distances symmetrically into [1.90, 2.15] A (target 2.03 A).
    bonded_keys: set[tuple[str, int]] = set()
    for k1, k2 in intended:
        if k1 not in cys_atoms or k2 not in cys_atoms:
            raise RuntimeError(f"Missing disulfide cysteine {k1} or {k2}")
        bonded_keys.add(k1)
        bonded_keys.add(k2)
        p1: Point3 = cys_atoms[k1]["SG"]["xyz"]  # type: ignore[assignment]
        p2: Point3 = cys_atoms[k2]["SG"]["xyz"]  # type: ignore[assignment]
        d = _dist(p1, p2)
        if not (1.90 <= d <= 2.15):
            mid = _scale(_add(p1, p2), 0.5)
            u = _norm(_sub(p2, p1))
            half = 0.5 * target_ss_dist
            cys_atoms[k1]["SG"]["xyz"] = _sub(mid, _scale(u, half))
            cys_atoms[k2]["SG"]["xyz"] = _add(mid, _scale(u, half))
            logs.append(f"adjusted disulfide {k1[0]}{k1[1]}-{k2[0]}{k2[1]} SG-SG {d:.2f} -> {target_ss_dist:.2f} A")
        else:
            logs.append(f"kept disulfide {k1[0]}{k1[1]}-{k2[0]}{k2[1]} SG-SG at {d:.2f} A")

    # 2. Separate any non-intended SG-SG pair closer than nonbonded_cutoff (2.60 A).
    intended_pairs_norm = {tuple(sorted((k1, k2))) for k1, k2 in intended}
    all_keys = sorted(cys_atoms.keys())
    for pass_idx in range(3):
        changed = False
        for i in range(len(all_keys)):
            for j in range(i + 1, len(all_keys)):
                k1, k2 = all_keys[i], all_keys[j]
                if tuple(sorted((k1, k2))) in intended_pairs_norm:
                    continue
                d = _dist(cys_atoms[k1]["SG"]["xyz"], cys_atoms[k2]["SG"]["xyz"])  # type: ignore[arg-type]
                if d < nonbonded_cutoff:
                    msg = _separate_nonbonded_sg_pair(
                        chains, cys_atoms, k1, k2, bonded_keys, min_sep=nonbonded_target
                    )
                    logs.append(msg)
                    changed = True
        if not changed:
            break

    # 3. Final hard verification on SG-SG distances and CB-SG covalent lengths.
    for i in range(len(all_keys)):
        for j in range(i + 1, len(all_keys)):
            k1, k2 = all_keys[i], all_keys[j]
            d = _dist(cys_atoms[k1]["SG"]["xyz"], cys_atoms[k2]["SG"]["xyz"])  # type: ignore[arg-type]
            if tuple(sorted((k1, k2))) in intended_pairs_norm:
                assert 1.85 <= d <= 2.18, f"Intended disulfide {k1}-{k2} out of specbond range: {d:.2f} A"
            else:
                assert d >= nonbonded_cutoff, f"Non-bonded pair {k1}-{k2} still close: {d:.2f} A"

    for k, atoms in sorted(cys_atoms.items()):
        if "CB" in atoms:
            cb_sg = _dist(atoms["CB"]["xyz"], atoms["SG"]["xyz"])  # type: ignore[arg-type]
            assert 1.65 <= cb_sg <= 2.00, f"{k} CB-SG bond distorted: {cb_sg:.2f} A"

    return intended, logs


def write_pdb(
    chains: dict[str, dict[int, tuple[str, list[dict[str, object]]]]],
    out_pdb: Path,
) -> dict[str, int]:
    """Write chains A and B separated by TER in standard PDB format."""
    lines: list[str] = []
    serial = 1
    counts: dict[str, int] = {}
    for ch in sorted(chains.keys()):
        resmap = chains[ch]
        counts[ch] = len(resmap)
        last_res = ("", 0)
        for rid in sorted(resmap.keys()):
            resname, alist = resmap[rid]
            last_res = (resname, rid)
            for atom in alist:
                aname = str(atom["name"])
                # Standard PDB 4-char atom-name alignment
                aname_fmt = f"{aname:<4}" if len(aname) == 4 else f" {aname:<3}"
                x, y, z = atom["xyz"]  # type: ignore[misc]
                bfac = float(atom["bfac"])  # type: ignore[arg-type]
                elem = str(atom["elem"]).upper()
                lines.append(
                    f"ATOM  {serial:5d} {aname_fmt:4s} {resname:>3s} {ch:1s}{rid:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfac:6.2f}          {elem:>2s}\n"
                )
                serial += 1
        lines.append(f"TER   {serial:5d}      {last_res[0]:>3s} {ch:1s}{last_res[1]:4d}\n")
        serial += 1
    lines.append("END\n")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("".join(lines))
    return counts


def verify_topology_dir(top_dir: Path, expected_chain_a_disulfides: int) -> None:
    """Parse pdb2gmx .top/.itp files and assert Chain A and Chain B disulfide counts."""
    top_file = top_dir / "topol.top"
    if not top_file.exists():
        raise SystemExit(f"Missing topology file: {top_file}")
    top_txt = top_file.read_text()
    if "[ intermolecular_interactions ]" in top_txt:
        raise SystemExit(f"Unexpected [ intermolecular_interactions ] in {top_file}; check chain disulfides")

    itp_a = top_dir / "topol_Protein_chain_A.itp"
    itp_b = top_dir / "topol_Protein_chain_B.itp"
    if not itp_a.exists() or not itp_b.exists():
        raise SystemExit(f"Expected two-chain .itp files in {top_dir} (check TER separation)")

    def _disulfide_pairs(itp_path: Path) -> list[tuple[int, int]]:
        sg_atom_to_resid: dict[int, int] = {}
        pairs: set[tuple[int, int]] = set()
        section = ""
        for raw in itp_path.read_text().splitlines():
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            m = re.match(r"^\[\s*([^\]]+?)\s*\]$", line)
            if m:
                section = m.group(1).strip().lower()
                continue
            parts = line.split()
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

    ss_pairs_a = _disulfide_pairs(itp_a)
    ss_pairs_b = _disulfide_pairs(itp_b)
    if len(ss_pairs_a) != expected_chain_a_disulfides:
        raise SystemExit(
            f"Chain A SG-SG disulfide count mismatch in {itp_a}: found {len(ss_pairs_a)} pairs {ss_pairs_a}, "
            f"expected {expected_chain_a_disulfides}"
        )
    if ss_pairs_b:
        raise SystemExit(f"Chain B must have 0 disulfides in {itp_b}, found SG-SG pairs {ss_pairs_b}")
    print(
        f"Verified GROMACS disulfides in {top_dir}: Chain A = {len(ss_pairs_a)} SG-SG bonds "
        f"{ss_pairs_a}, Chain B = 0 disulfides"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prep", help="Convert AF3 mmCIF to GROMACS-ready two-chain PDB")
    p_prep.add_argument("--cif", type=Path, required=True)
    p_prep.add_argument("--out_pdb", type=Path, required=True)
    p_prep.add_argument("--mode", choices=("pepseq", "native"), default="pepseq")

    p_ver = sub.add_parser("verify_topol", help="Verify pdb2gmx CYS2 disulfide assignments")
    p_ver.add_argument("--top_dir", type=Path, required=True)
    p_ver.add_argument("--expected_chain_a_ss", type=int, default=5)

    args = ap.parse_args()
    if args.cmd == "prep":
        if not args.cif.exists():
            raise SystemExit(f"Missing input CIF: {args.cif}")
        chains = parse_cif_heavy_atoms(args.cif)
        if "A" not in chains or "B" not in chains:
            raise SystemExit(f"Expected chains A and B in {args.cif}, got {sorted(chains.keys())}")
        intended, logs = enforce_disulfides(chains, mode=args.mode)
        counts = write_pdb(chains, args.out_pdb)
        print(f"Wrote {args.out_pdb} (chains={counts}, intended_disulfides={len(intended)})")
        for msg in logs:
            print(f"  {msg}")
    elif args.cmd == "verify_topol":
        verify_topology_dir(args.top_dir, args.expected_chain_a_ss)


if __name__ == "__main__":
    main()
