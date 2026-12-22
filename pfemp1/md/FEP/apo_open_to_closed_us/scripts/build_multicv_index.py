#!/usr/bin/env python3
"""Append the 7 multi-coordinate CA CV groups to a GROMACS .ndx file.

Pure Python 3 standard library. Reads a GROMACS .gro structure (1-based HB3VAR03 1-719),
extracts CA atom indices for the seven non-overlapping multi-coordinate pull groups,
validates exact atom counts, and updates an existing index.ndx idempotently (replacing
any prior CV_* groups).
"""

from __future__ import annotations

import argparse
from pathlib import Path

# Group definitions in HB3VAR03 (1-719) residue numbering:
# 1. CV_TURN_659_664    ( 6 CA): EB/EBS turn segment closing onto core helix 3
# 2. CV_EB_652_657      ( 6 CA): N-terminal EB helix span carrying D652, F655, F656
# 3. CV_EBS_N_665_670   ( 6 CA): N-terminal EBS helix span carrying E666
# 4. CV_EBS_C_672_677   ( 6 CA): C-terminal EBS helix span packing against EB when closed
# 5. CV_CORE_CH3_702_709( 8 CA): Rigid CIDR core helix 3 anchor
# 6. CV_CORE_CH1_573_580( 8 CA): Rigid CIDR core helix 1 anchor
# 7. CV_DBL_320_365     (46 CA): NTS-DBLalpha wall segment facing CIDRalpha1.4
CV_GROUPS: tuple[tuple[str, tuple[int, int]], ...] = (
    ("CV_TURN_659_664", (659, 664)),
    ("CV_EB_652_657", (652, 657)),
    ("CV_EBS_N_665_670", (665, 670)),
    ("CV_EBS_C_672_677", (672, 677)),
    ("CV_CORE_CH3_702_709", (702, 709)),
    ("CV_CORE_CH1_573_580", (573, 580)),
    ("CV_DBL_320_365", (320, 365)),
)

# Single-atom backbone H-bond endpoints for optional flat-bottom EBS helix restraints
# (668->672, 669->673, 670->674, 674->678: the four i->i+4 O--N pairs that opened in w11).
EBS_HBOND_ATOMS: tuple[tuple[str, int, str], ...] = (
    ("HB_O_668", 668, "O"),
    ("HB_N_672", 672, "N"),
    ("HB_O_669", 669, "O"),
    ("HB_N_673", 673, "N"),
    ("HB_O_670", 670, "O"),
    ("HB_N_674", 674, "N"),
    ("HB_O_674", 674, "O"),
    ("HB_N_678", 678, "N"),
)


def parse_gro_atom_indices(gro_path: Path, atom_names: set[str]) -> dict[tuple[int, str], int]:
    """Return {(resid, atomname): 1_based_atom_index} for protein residues 1..719 in a .gro file."""
    lines = gro_path.read_text().splitlines()
    if len(lines) < 3:
        raise SystemExit(f"Malformed .gro file: {gro_path}")
    n_atoms = int(lines[1].strip())
    amap: dict[tuple[int, str], int] = {}
    for line in lines[2 : 2 + n_atoms]:
        resnr = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        atomnr = int(line[15:20])
        if resname in ("SOL", "HOH", "NA", "CL", "NA+", "CL-", "K"):
            continue
        if 1 <= resnr <= 719 and atomname in atom_names:
            key = (resnr, atomname)
            if key in amap:
                raise SystemExit(f"Duplicate protein atom {key} in {gro_path}")
            amap[key] = atomnr
    return amap


def parse_gro_ca_indices(gro_path: Path) -> dict[int, int]:
    """Return {resid: 1_based_atom_index} for CA atoms of protein residues 1..719 in a .gro file."""
    lines = gro_path.read_text().splitlines()
    if len(lines) < 3:
        raise SystemExit(f"Malformed .gro file: {gro_path}")
    n_atoms = int(lines[1].strip())
    ca_map: dict[int, int] = {}
    for line in lines[2 : 2 + n_atoms]:
        resnr = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        atomnr = int(line[15:20])
        if resname in ("SOL", "HOH", "NA", "CL", "NA+", "CL-", "K"):
            continue
        if 1 <= resnr <= 719 and atomname == "CA":
            if resnr in ca_map:
                raise SystemExit(f"Duplicate protein CA for residue {resnr} in {gro_path}")
            ca_map[resnr] = atomnr
    return ca_map


def parse_ndx_sections(ndx_path: Path) -> list[tuple[str, list[int]]]:
    """Parse GROMACS .ndx file into an ordered list of (group_name, [atom_indices])."""
    sections: list[tuple[str, list[int]]] = []
    cur_name: str | None = None
    cur_vals: list[int] = []
    for raw in ndx_path.read_text().splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("[") and s.endswith("]"):
            if cur_name is not None:
                sections.append((cur_name, cur_vals))
            cur_name = s[1:-1].strip()
            cur_vals = []
        elif cur_name is not None:
            cur_vals.extend(int(tok) for tok in s.split())
    if cur_name is not None:
        sections.append((cur_name, cur_vals))
    return sections


def write_ndx(ndx_path: Path, sections: list[tuple[str, list[int]]]) -> None:
    """Write GROMACS .ndx with standard 15-integers-per-line wrapping."""
    lines: list[str] = []
    for name, idxs in sections:
        lines.append(f"[ {name} ]\n")
        for i in range(0, len(idxs), 15):
            chunk = idxs[i : i + 15]
            lines.append(" ".join(f"{x:6d}" for x in chunk) + "\n")
    ndx_path.write_text("".join(lines))


def build_cv_groups(gro_path: Path) -> list[tuple[str, list[int]]]:
    ca_map = parse_gro_ca_indices(gro_path)
    out: list[tuple[str, list[int]]] = []
    for gname, (r_lo, r_hi) in CV_GROUPS:
        expected_n = r_hi - r_lo + 1
        idxs: list[int] = []
        for r in range(r_lo, r_hi + 1):
            if r not in ca_map:
                raise SystemExit(f"Missing CA atom for HB3VAR03 residue {r} in {gro_path}")
            idxs.append(ca_map[r])
        if len(idxs) != expected_n:
            raise SystemExit(f"Group {gname} expected {expected_n} CAs, found {len(idxs)}")
        out.append((gname, idxs))
    return out


def build_ebs_hbond_groups(gro_path: Path) -> list[tuple[str, list[int]]]:
    amap = parse_gro_atom_indices(gro_path, {"O", "N"})
    out: list[tuple[str, list[int]]] = []
    for gname, resid, atomname in EBS_HBOND_ATOMS:
        key = (resid, atomname)
        if key not in amap:
            raise SystemExit(f"Missing atom {key} for group {gname} in {gro_path}")
        out.append((gname, [amap[key]]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gro", type=Path, required=True, help="Equilibrated .gro file (HB3VAR03 1-719)")
    ap.add_argument("--in_ndx", type=Path, default=None, help="Existing make_ndx index file to extend")
    ap.add_argument("--out_ndx", type=Path, required=True, help="Output index file path")
    ap.add_argument(
        "--with_ebs_hbonds",
        action="store_true",
        help="Also append single-atom HB_O_*/HB_N_* groups for EBS flat-bottom helix restraints",
    )
    args = ap.parse_args()

    if not args.gro.exists():
        raise SystemExit(f"Missing .gro file: {args.gro}")

    sections: list[tuple[str, list[int]]] = []
    if args.in_ndx is not None and args.in_ndx.exists():
        sections = [
            (name, idxs)
            for name, idxs in parse_ndx_sections(args.in_ndx)
            if not name.startswith("CV_") and not (args.with_ebs_hbonds and name.startswith("HB_"))
        ]

    new_groups = build_cv_groups(args.gro)
    if args.with_ebs_hbonds:
        new_groups.extend(build_ebs_hbond_groups(args.gro))
    sections.extend(new_groups)
    args.out_ndx.parent.mkdir(parents=True, exist_ok=True)
    write_ndx(args.out_ndx, sections)

    summary = ", ".join(f"{name}={len(idxs)}" for name, idxs in new_groups)
    print(f"Wrote {args.out_ndx} with groups ({summary})")


if __name__ == "__main__":
    main()
