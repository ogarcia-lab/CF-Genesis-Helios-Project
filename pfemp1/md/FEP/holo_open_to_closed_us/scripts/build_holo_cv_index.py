#!/usr/bin/env python3
"""Two-chain-aware CV index builder and MDP stamper for 4D pocket-only holo US.

Pure Python 3 standard library. Handles GROMACS .gro residue-number reset between
Chain A (HB3VAR03 1-719) and Chain B (DP4_15715 1-103), ignoring solvent and ions.

Subcommands:
  build   Append/replace the 8 CA pull groups in a GROMACS .ndx file idempotently.
  stamp   Substitute __X1__..__X4__ (4 pocket CVs) and __K_POCKET__ into an MDP template.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

SOLVENT_IONS = frozenset({"SOL", "HOH", "NA", "CL", "NA+", "CL-", "K"})
POCKET_CVS = ("d_turn_ch3", "d_ebsN_ch1", "d_eb_ebsN", "d_eb_ebsC")
TOKENS = ("__X1__", "__X2__", "__X3__", "__X4__")

# (group_name, chain_label, r_lo, r_hi)
# Chain A = HB3VAR03 (1..719); Chain B = DP4_15715 (1..103).
HOLO_CV_GROUPS: tuple[tuple[str, str, int, int], ...] = (
    ("CV_TURN_659_664", "A", 659, 664),      # group 1 (6 CA)
    ("CV_EB_652_657", "A", 652, 657),        # group 2 (6 CA)
    ("CV_EBS_N_665_670", "A", 665, 670),     # group 3 (6 CA)
    ("CV_EBS_C_672_677", "A", 672, 677),     # group 4 (6 CA)
    ("CV_CORE_CH3_702_709", "A", 702, 709),  # group 5 (8 CA)
    ("CV_CORE_CH1_573_580", "A", 573, 580),  # group 6 (8 CA)
    ("CV_DBL_320_365", "A", 320, 365),       # group 7 (46 CA)
    ("CV_BINDER_B", "B", 1, 103),            # group 8 (103 CA)
)


def parse_gro_two_chain_ca_indices(gro_path: Path) -> tuple[dict[int, int], dict[int, int]]:
    """Return ({resid: 1_based_atom_idx}_A, {resid: 1_based_atom_idx}_B) for CA atoms.

    Uses the 1-based atom line position (not wrapped line[15:20]) so indices remain
    exact even for solvated boxes exceeding 99,999 atoms.
    """
    lines = gro_path.read_text().splitlines()
    if len(lines) < 3:
        raise SystemExit(f"Malformed .gro file: {gro_path}")
    n_atoms = int(lines[1].strip())
    if len(lines) < 2 + n_atoms:
        raise SystemExit(
            f"Truncated .gro file {gro_path}: header says {n_atoms} atoms, found {len(lines) - 2}"
        )

    chain_a: dict[int, int] = {}
    chain_b: dict[int, int] = {}
    chain_idx = 0
    prev_resnr: int | None = None

    for atom_pos, line in enumerate(lines[2 : 2 + n_atoms], start=1):
        resnr = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        if resname in SOLVENT_IONS:
            continue
        if prev_resnr is not None and resnr < prev_resnr:
            chain_idx += 1
            if chain_idx > 1:
                raise SystemExit(
                    f"Unexpected third protein chain at atom {atom_pos} (resnr {resnr} < {prev_resnr}) in {gro_path}"
                )
        prev_resnr = resnr
        if atomname != "CA":
            continue
        target = chain_a if chain_idx == 0 else chain_b
        if resnr in target:
            chain_lbl = "A" if chain_idx == 0 else "B"
            raise SystemExit(f"Duplicate CA for Chain {chain_lbl} residue {resnr} in {gro_path}")
        target[resnr] = atom_pos

    if len(chain_a) != 719 or set(chain_a.keys()) != set(range(1, 720)):
        raise SystemExit(
            f"Expected 719 contiguous Chain A CAs (1..719) in {gro_path}, found {len(chain_a)}"
        )
    if len(chain_b) != 103 or set(chain_b.keys()) != set(range(1, 104)):
        raise SystemExit(
            f"Expected 103 contiguous Chain B CAs (1..103) in {gro_path}, found {len(chain_b)}"
        )
    return chain_a, chain_b


def parse_ndx_sections(ndx_path: Path) -> list[tuple[str, list[int]]]:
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
    lines: list[str] = []
    for name, idxs in sections:
        lines.append(f"[ {name} ]\n")
        for i in range(0, len(idxs), 15):
            chunk = idxs[i : i + 15]
            lines.append(" ".join(f"{x:6d}" for x in chunk) + "\n")
    ndx_path.write_text("".join(lines))


def cmd_build(args: argparse.Namespace) -> None:
    chain_a, chain_b = parse_gro_two_chain_ca_indices(args.gro)
    new_groups: list[tuple[str, list[int]]] = []
    for gname, chain_lbl, r_lo, r_hi in HOLO_CV_GROUPS:
        cmap = chain_a if chain_lbl == "A" else chain_b
        idxs = [cmap[r] for r in range(r_lo, r_hi + 1)]
        expected = r_hi - r_lo + 1
        if len(idxs) != expected:
            raise SystemExit(f"Group {gname} expected {expected} CAs, found {len(idxs)}")
        new_groups.append((gname, idxs))

    new_names = {g for g, _ in new_groups}
    kept: list[tuple[str, list[int]]] = []
    if args.in_ndx is not None:
        for name, idxs in parse_ndx_sections(args.in_ndx):
            if name not in new_names:
                kept.append((name, idxs))

    write_ndx(args.out_ndx, kept + new_groups)
    print(f"Wrote {args.out_ndx} with {len(kept)} base groups + {len(new_groups)} holo CV groups:")
    for gname, idxs in new_groups:
        print(f"  {gname:22s} n={len(idxs):3d}  first={idxs[0]}  last={idxs[-1]}")


def cmd_stamp(args: argparse.Namespace) -> None:
    row: dict[str, str] | None = None
    with args.string_csv.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["win_id"] == args.win_id:
                row = r
                break
    if row is None:
        raise SystemExit(f"win_id {args.win_id!r} not found in {args.string_csv}")

    text = args.template.read_text()
    for tok, col in zip(TOKENS, POCKET_CVS):
        val = f"{float(row[col]):.5f}"
        if tok not in text:
            raise SystemExit(f"Template {args.template} missing placeholder {tok}")
        text = text.replace(tok, val)
    if "__K_POCKET__" not in text:
        raise SystemExit(f"Template {args.template} missing placeholder __K_POCKET__")
    text = text.replace("__K_POCKET__", f"{args.k_pocket:.1f}")
    if "__" in text:
        leftover = [tok for tok in text.split() if "__" in tok]
        raise SystemExit(f"Unsubstituted placeholder token(s) remain in stamped MDP: {leftover}")

    args.out_mdp.write_text(text)
    vals_str = " ".join(f"{c}={float(row[c]):.4f}" for c in POCKET_CVS)
    print(f"Stamped {args.out_mdp} for {args.win_id} (k_pocket={args.k_pocket:.1f}): {vals_str}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_build = sub.add_parser("build", help="Append/replace 8 holo CA CV groups in an .ndx file")
    p_build.add_argument("--gro", type=Path, required=True, help="Input 2-chain .gro file (719 + 103 aa)")
    p_build.add_argument("--in_ndx", type=Path, default=None, help="Existing .ndx file to extend")
    p_build.add_argument("--out_ndx", type=Path, required=True, help="Output .ndx file path")
    p_build.set_defaults(func=cmd_build)

    p_stamp = sub.add_parser("stamp", help="Stamp 4D pocket CV targets and force constant into MDP")
    p_stamp.add_argument("--template", type=Path, required=True, help="MDP template path")
    p_stamp.add_argument("--string_csv", type=Path, required=True, help="Path to string_iter_16.csv")
    p_stamp.add_argument("--win_id", required=True, help="Window ID (e.g., w01..w21)")
    p_stamp.add_argument("--k_pocket", type=float, required=True, help="Force constant (kJ/mol/nm^2)")
    p_stamp.add_argument("--out_mdp", type=Path, required=True, help="Output MDP path")
    p_stamp.set_defaults(func=cmd_stamp)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
