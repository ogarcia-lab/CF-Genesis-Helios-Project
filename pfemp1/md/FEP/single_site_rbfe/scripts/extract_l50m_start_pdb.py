#!/usr/bin/env python3
"""Extract clean standard-MET starting PDBs for sequential combo RBFE from L50M mut_lam17_21f.pdb.

Pure Python 3 standard library. Reads frame 20 (t = 5.00 ns) of L50M/complex/mut_lam17_21f.pdb,
strips all hydrogens so `pdb2gmx -ignh` rebuilds standard AMBER hydrogens, converts hybrid
residue B:50 L2M to standard MET (CD1 -> SD, DCE -> CE, drop dummy CD2), writes both:
  inputs/dp4_14464_L50M_core_start.pdb  (Chain A 502-719 + Chain B 1-103)
  inputs/dp4_14464_L50M_free_start.pdb  (Chain B 1-103)
and verifies all atom/residue counts, MET bond lengths, 5 Chain A disulfides, and 0 Chain B Cys.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

SS_PAIRS = ((526, 614), (542, 553), (596, 608), (605, 719), (612, 710))
MET_HEAVY = ("N", "CA", "C", "O", "CB", "CG", "SD", "CE")


def dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def fmt_atom(serial: int, aname: str, resn: str, ch: str, resid: int, xyz: tuple[float, float, float]) -> str:
    an_fmt = f"{aname:<4s}" if len(aname) == 4 else f" {aname:<3s}"
    elem = aname.lstrip("0123456789")[0]
    return (
        f"ATOM  {serial:5d} {an_fmt} {resn:>3s} {ch}{resid:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           {elem}\n"
    )


def main() -> None:
    repo_root = Path(__file__).resolve().parents[5]
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--in_pdb",
        type=Path,
        default=repo_root / "_inbox/single_site_rbfe_r2/runs_r2/L50M/complex/mut_lam17_21f.pdb",
    )
    ap.add_argument(
        "--out_core",
        type=Path,
        default=repo_root / "pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_L50M_core_start.pdb",
    )
    ap.add_argument(
        "--out_free",
        type=Path,
        default=repo_root / "pfemp1/md/FEP/single_site_rbfe/inputs/dp4_14464_L50M_free_start.pdb",
    )
    ap.add_argument("--frame_idx", type=int, default=20, help="0-based MODEL index (default 20 = 5.0 ns)")
    args = ap.parse_args()

    models: list[list[str]] = []
    cur: list[str] = []
    for line in args.in_pdb.read_text().splitlines():
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ATOM"):
            cur.append(line)
        elif line.startswith("ENDMDL") and cur:
            models.append(cur)
            cur = []
    if cur:
        models.append(cur)
    if args.frame_idx < 0 or args.frame_idx >= len(models):
        raise SystemExit(f"frame_idx {args.frame_idx} out of range (0..{len(models)-1})")

    chain_a: list[tuple[str, str, int, tuple[float, float, float]]] = []
    chain_b: list[tuple[str, str, int, tuple[float, float, float]]] = []
    seen_b50: dict[str, tuple[float, float, float]] = {}
    res_a: dict[int, str] = {}
    res_b: dict[int, str] = {}
    sg_a: dict[int, tuple[float, float, float]] = {}

    for line in models[args.frame_idx]:
        an = line[12:16].strip()
        if an.lstrip("0123456789").startswith("H"):
            continue
        resn = line[17:20].strip()
        ch = line[21]
        ri = int(line[22:26].strip())
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))

        if ch == "A":
            if resn in ("CYX", "CYS2"):
                resn = "CYS"
            elif resn in ("HID", "HIE", "HIP"):
                resn = "HIS"
            chain_a.append((an, resn, ri, xyz))
            res_a[ri] = resn
            if resn == "CYS" and an == "SG":
                sg_a[ri] = xyz
        elif ch == "B":
            if ri == 50:
                if resn != "L2M":
                    raise SystemExit(f"Expected L2M at B:50, found {resn}")
                if an == "CD2":
                    continue  # drop Leu dummy methyl
                if an == "CD1":
                    an = "SD"
                elif an == "DCE":
                    an = "CE"
                resn = "MET"
                seen_b50[an] = xyz
            else:
                if resn in ("HID", "HIE", "HIP"):
                    resn = "HIS"
            chain_b.append((an, resn, ri, xyz))
            res_b[ri] = resn

    # Sanity assertions
    assert set(res_a.keys()) == set(range(502, 720)), f"Bad Chain A range: {min(res_a)}..{max(res_a)}"
    assert set(res_b.keys()) == set(range(1, 104)), f"Bad Chain B range: {min(res_b)}..{max(res_b)}"
    assert set(seen_b50.keys()) == set(MET_HEAVY), f"Bad B:50 MET atoms: {sorted(seen_b50.keys())}"
    assert res_b[87] == "THR", f"Expected B:87 THR, got {res_b[87]}"
    assert not any(rn == "CYS" for rn in res_b.values()), "Unexpected CYS in Chain B"

    d_cg_sd = dist(seen_b50["CG"], seen_b50["SD"])
    d_sd_ce = dist(seen_b50["SD"], seen_b50["CE"])
    assert 1.75 <= d_cg_sd <= 1.88, f"Bad MET CG-SD length: {d_cg_sd:.3f} A"
    assert 1.75 <= d_sd_ce <= 1.88, f"Bad MET SD-CE length: {d_sd_ce:.3f} A"

    ss_lens = []
    for r1, r2 in SS_PAIRS:
        d = dist(sg_a[r1], sg_a[r2])
        assert 1.90 <= d <= 2.15, f"Disulfide {r1}-{r2} out of range: {d:.3f} A"
        ss_lens.append(f"{r1}-{r2}:{d:.3f}")

    # Write core PDB (Chain A + Chain B)
    core_lines: list[str] = []
    serial = 1
    for an, resn, ri, xyz in chain_a:
        core_lines.append(fmt_atom(serial, an, resn, "A", ri, xyz))
        serial += 1
    core_lines.append("TER\n")
    for an, resn, ri, xyz in chain_b:
        core_lines.append(fmt_atom(serial, an, resn, "B", ri, xyz))
        serial += 1
    core_lines.append("TER\nEND\n")
    args.out_core.write_text("".join(core_lines))

    # Write free PDB (Chain B only, exact same coordinates)
    free_lines: list[str] = []
    serial = 1
    for an, resn, ri, xyz in chain_b:
        free_lines.append(fmt_atom(serial, an, resn, "B", ri, xyz))
        serial += 1
    free_lines.append("TER\nEND\n")
    args.out_free.write_text("".join(free_lines))

    print(f"Wrote {args.out_core} ({len(chain_a)} A + {len(chain_b)} B heavy atoms)")
    print(f"Wrote {args.out_free} ({len(chain_b)} B heavy atoms)")
    print(f"Frame {args.frame_idx}: B:50 MET (CG-SD={d_cg_sd:.3f} A, SD-CE={d_sd_ce:.3f} A), B:87={res_b[87]}, Chain B Cys=0")
    print(f"Chain A disulfides (A): {', '.join(ss_lens)}")


if __name__ == "__main__":
    main()
