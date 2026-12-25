#!/usr/bin/env python3
"""Ensure a pmx-mutated Gln amide places NE2 (donor) closer to a target acceptor than OE1.

Pure Python 3 standard library. Detects OE1/DOE1, NE2/DNE2, parent CD (bonded < 1.55 A to
both), CG (bonded < 1.75 A to CD), and NE2-bonded hydrogens (< 1.30 A to NE2). If OE1 sits
closer to the target atom than NE2, performs an exact rigid-body 180 deg rotation about the
CG -> CD axis and verifies all amide bond lengths are preserved to < 0.002 A.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path


def vsub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vadd(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vdot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vdist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    d = vsub(a, b)
    return math.sqrt(vdot(d, d))


def rot180_about_axis(
    pt: tuple[float, float, float],
    origin: tuple[float, float, float],
    unit_axis: tuple[float, float, float],
) -> tuple[float, float, float]:
    r = vsub(pt, origin)
    proj = 2.0 * vdot(r, unit_axis)
    return vadd(origin, (proj * unit_axis[0] - r[0], proj * unit_axis[1] - r[1], proj * unit_axis[2] - r[2]))


def format_pdb_xyz(line: str, xyz: tuple[float, float, float]) -> str:
    return f"{line[:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{line[54:]}"


def is_h_name(aname: str) -> bool:
    stripped = aname.lstrip("0123456789")
    return stripped.startswith("H")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", type=Path, required=True)
    ap.add_argument("--chain", default="B")
    ap.add_argument("--resid", type=int, default=90)
    ap.add_argument("--target_chain", default="A")
    ap.add_argument("--target_resid", type=int, default=648)
    ap.add_argument("--target_atom", default="O")
    args = ap.parse_args()

    lines = args.pdb.read_text().splitlines(keepends=True)
    res_atoms: list[tuple[int, str, tuple[float, float, float]]] = []
    target_xyz: tuple[float, float, float] | None = None

    for idx, line in enumerate(lines):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        rn = int(line[22:26].strip())
        an = line[12:16].strip()
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if ch == args.chain and rn == args.resid:
            res_atoms.append((idx, an, xyz))
        if ch == args.target_chain and rn == args.target_resid and an == args.target_atom:
            target_xyz = xyz

    if target_xyz is None:
        raise SystemExit(
            f"ERROR: Target atom {args.target_chain}:{args.target_resid}.{args.target_atom} not found in {args.pdb}"
        )
    if not res_atoms:
        raise SystemExit(f"ERROR: Residue {args.chain}:{args.resid} not found in {args.pdb}")

    oe1_hits = [a for a in res_atoms if a[1].upper() in ("OE1", "DOE1")]
    ne2_hits = [a for a in res_atoms if a[1].upper() in ("NE2", "DNE2")]
    if len(oe1_hits) != 1 or len(ne2_hits) != 1:
        names = [a[1] for a in res_atoms]
        raise SystemExit(
            f"ERROR: Could not uniquely locate OE1/DOE1 and NE2/DNE2 in {args.chain}:{args.resid}; atoms={names}"
        )
    oe1 = oe1_hits[0]
    ne2 = ne2_hits[0]

    # Locate parent amide carbon (CD-like) bonded < 1.55 A to both OE1 and NE2
    cd_hits = [
        a for a in res_atoms
        if a[0] not in (oe1[0], ne2[0])
        and not is_h_name(a[1])
        and vdist(a[2], oe1[2]) < 1.55
        and vdist(a[2], ne2[2]) < 1.55
    ]
    if len(cd_hits) != 1:
        names = [(a[1], round(vdist(a[2], oe1[2]), 2), round(vdist(a[2], ne2[2]), 2)) for a in res_atoms]
        raise SystemExit(f"ERROR: Could not uniquely locate amide parent CD in {args.chain}:{args.resid}: {names}")
    cd = cd_hits[0]

    # Locate CG-like heavy atom bonded < 1.75 A to CD and distinct from OE1/NE2
    cg_hits = [
        a for a in res_atoms
        if a[0] not in (oe1[0], ne2[0], cd[0])
        and not is_h_name(a[1])
        and vdist(a[2], cd[2]) < 1.75
    ]
    if len(cg_hits) != 1:
        names = [(a[1], round(vdist(a[2], cd[2]), 2)) for a in res_atoms]
        raise SystemExit(f"ERROR: Could not uniquely locate CG bonded to {cd[1]} in {args.chain}:{args.resid}: {names}")
    cg = cg_hits[0]

    # Locate hydrogens bonded < 1.30 A to NE2
    ne2_hs = [
        a for a in res_atoms
        if a[0] not in (oe1[0], ne2[0], cd[0], cg[0])
        and is_h_name(a[1])
        and vdist(a[2], ne2[2]) < 1.30
    ]

    d_ne2_before = vdist(ne2[2], target_xyz)
    d_oe1_before = vdist(oe1[2], target_xyz)
    print(
        f"Amide check {args.chain}:{args.resid} ({cg[1]}-{cd[1]} axis; {len(ne2_hs)} H on {ne2[1]}) "
        f"vs {args.target_chain}:{args.target_resid}.{args.target_atom}: "
        f"d({ne2[1]})={d_ne2_before:.3f} A, d({oe1[1]})={d_oe1_before:.3f} A"
    )

    if d_ne2_before <= d_oe1_before:
        print(f"Orientation OK ({ne2[1]} already closer than {oe1[1]}); no flip applied.")
        return

    axis_raw = vsub(cd[2], cg[2])
    axis_len = math.sqrt(vdot(axis_raw, axis_raw))
    if axis_len < 1e-6:
        raise SystemExit("ERROR: Degenerate CG->CD axis vector")
    unit_axis = (axis_raw[0] / axis_len, axis_raw[1] / axis_len, axis_raw[2] / axis_len)

    # Record pre-rotation bond lengths
    b_cd_oe1_pre = vdist(cd[2], oe1[2])
    b_cd_ne2_pre = vdist(cd[2], ne2[2])
    b_ne2_h_pre = [vdist(ne2[2], h[2]) for h in ne2_hs]

    new_oe1 = rot180_about_axis(oe1[2], cd[2], unit_axis)
    new_ne2 = rot180_about_axis(ne2[2], cd[2], unit_axis)
    new_hs = [rot180_about_axis(h[2], cd[2], unit_axis) for h in ne2_hs]

    # Verify bond-length preservation (< 0.002 A tolerance after PDB 0.001 A rounding)
    def round3(p: tuple[float, float, float]) -> tuple[float, float, float]:
        return (round(p[0], 3), round(p[1], 3), round(p[2], 3))

    r_oe1, r_ne2 = round3(new_oe1), round3(new_ne2)
    r_hs = [round3(hp) for hp in new_hs]
    diffs = [
        abs(vdist(cd[2], r_oe1) - b_cd_oe1_pre),
        abs(vdist(cd[2], r_ne2) - b_cd_ne2_pre),
    ] + [abs(vdist(r_ne2, rh) - bp) for rh, bp in zip(r_hs, b_ne2_h_pre)]
    if max(diffs) >= 0.002:
        raise SystemExit(f"ERROR: Bond-length preservation failed (max diff={max(diffs):.5f} A)")

    lines[oe1[0]] = format_pdb_xyz(lines[oe1[0]], new_oe1)
    lines[ne2[0]] = format_pdb_xyz(lines[ne2[0]], new_ne2)
    for h, nh in zip(ne2_hs, new_hs):
        lines[h[0]] = format_pdb_xyz(lines[h[0]], nh)

    args.pdb.write_text("".join(lines))
    d_ne2_after = vdist(r_ne2, target_xyz)
    d_oe1_after = vdist(r_oe1, target_xyz)
    print(
        f"Flipped {args.chain}:{args.resid} amide 180 deg around {cg[1]}->{cd[1]} "
        f"(max bond diff={max(diffs):.5f} A): "
        f"d({ne2[1]})={d_ne2_after:.3f} A, d({oe1[1]})={d_oe1_after:.3f} A"
    )


if __name__ == "__main__":
    main()
