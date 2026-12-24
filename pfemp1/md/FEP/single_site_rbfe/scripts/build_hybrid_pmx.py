#!/usr/bin/env python3
"""Helper for building and auditing pmx AMBER99SB*-ILDN hybrid structures and topologies.

Subcommands:
  locate_ff       Find pmx's amber99sb*ildn*mut.ff directory (requires pmx).
  mutate_chain_b  Mutate a single Chain B residue with pmx and optionally merge with Chain A.
  verify_topol    Pure-Python audit of disulfides, hybrid B-states, dummy atoms, and charge neutrality.
"""

import argparse
import glob
import inspect
import os
import re
import sys

AA1_TO_3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


def cmd_locate_ff(_args):
    import pmx  # noqa: PLC0415

    pmx_dir = os.path.dirname(os.path.abspath(pmx.__file__))
    search_roots = [
        os.path.join(pmx_dir, "data", "mutff"),
        os.path.join(pmx_dir, "data", "mutff45"),
        os.path.join(pmx_dir, "data"),
    ]
    candidates = []
    for root in search_roots:
        if os.path.isdir(root):
            for pat in ("*amber99sb*ildn*mut.ff", "*amber99sb*mut.ff"):
                for match in sorted(glob.glob(os.path.join(root, pat))):
                    if os.path.isdir(match) and match not in candidates:
                        candidates.append(match)
    if not candidates:
        sys.exit(f"ERROR: Could not locate AMBER99SB*-ILDN mut.ff under {pmx_dir}/data")

    # Prefer amber99sb-star-ildn-mut.ff or amber99sbstar-ildn-mut.ff
    def rank(path):
        name = os.path.basename(path).lower()
        if name == "amber99sb-star-ildn-mut.ff":
            return 0
        if name == "amber99sbstar-ildn-mut.ff":
            return 1
        if "star" in name and "ildn" in name:
            return 2
        if "ildn" in name:
            return 3
        return 4

    best = sorted(candidates, key=rank)[0]
    ff_name = os.path.basename(best)
    if ff_name.endswith(".ff"):
        ff_name = ff_name[:-3]
    print(f"{best} {ff_name}")


def _parse_pdb_residues(path):
    res = {}
    with open(path, "r") as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                ri = int(line[22:26].strip())
                rn = line[17:20].strip()
                res[ri] = rn
    return res


def _is_matching_aa3(resn, aa1):
    target = AA1_TO_3[aa1]
    if aa1 == "H" and resn in ("HIS", "HID", "HIE", "HIP"):
        return True
    if aa1 == "C" and resn in ("CYS", "CYX", "CYS2"):
        return True
    return resn == target


def _write_chain_lines(fh, path, chain_id, serial_start):
    serial = serial_start
    with open(path, "r") as inp:
        for line in inp:
            if line.startswith(("ATOM", "HETATM")):
                out = f"{line[:6]}{serial:5d}{line[11:21]}{chain_id}{line[22:]}"
                fh.write(out)
                serial += 1
    return serial


def cmd_mutate_chain_b(args):
    import pmx  # noqa: PLC0415
    try:
        from pmx.alchemy import mutate  # noqa: PLC0415
    except ImportError:
        from pmx import mutate  # noqa: PLC0415

    wt_aa = args.wt_aa.upper()
    mut_aa = args.mut_aa.upper()
    if wt_aa not in AA1_TO_3 or mut_aa not in AA1_TO_3:
        sys.exit(f"ERROR: Invalid amino acid code(s): {wt_aa} -> {mut_aa}")

    in_res = _parse_pdb_residues(args.in_pdb)
    if args.resid not in in_res:
        sys.exit(f"ERROR: Residue {args.resid} not found in {args.in_pdb}")
    if not _is_matching_aa3(in_res[args.resid], wt_aa):
        sys.exit(
            f"ERROR: Expected {AA1_TO_3[wt_aa]} at resid {args.resid}, "
            f"found {in_res[args.resid]} in {args.in_pdb}"
        )

    m = pmx.Model(args.in_pdb, rename_atoms=True)
    sig = inspect.signature(mutate)
    kwargs = {"m": m, "mut_resid": args.resid, "mut_resname": mut_aa, "ff": args.ff}
    if "mut_chain" in sig.parameters:
        # Check which chain id pmx assigned in the loaded model
        chain_ids = sorted({a.chain_id for a in m.atoms if getattr(a, "chain_id", None)})
        if len(chain_ids) == 1 and chain_ids[0]:
            kwargs["mut_chain"] = chain_ids[0]
        elif "B" in chain_ids:
            kwargs["mut_chain"] = "B"
    m2 = mutate(**kwargs)

    # Ensure output directory exists and force chain ID 'B'
    os.makedirs(os.path.dirname(os.path.abspath(args.out_pdb)), exist_ok=True)
    tmp_mut = args.out_pdb + ".pmx_raw.pdb"
    m2.write(tmp_mut)

    with open(args.out_pdb, "w") as out:
        _write_chain_lines(out, tmp_mut, "B", 1)
        out.write("TER\nEND\n")
    os.remove(tmp_mut)

    # Verify output hybrid residue name and unchanged neighbors
    out_res = _parse_pdb_residues(args.out_pdb)
    expected_hyb = f"{wt_aa}2{mut_aa}"
    if out_res.get(args.resid) != expected_hyb:
        sys.exit(
            f"ERROR: Expected hybrid residue {expected_hyb} at resid {args.resid}, "
            f"got {out_res.get(args.resid)}"
        )
    if len(out_res) != len(in_res):
        sys.exit(f"ERROR: Residue count changed from {len(in_res)} to {len(out_res)}")
    for ri, rn in in_res.items():
        if ri != args.resid and out_res.get(ri) != rn:
            sys.exit(f"ERROR: Neighbor residue {ri} changed from {rn} to {out_res.get(ri)}")

    print(
        f"Verified hybrid Chain B PDB: {args.out_pdb} "
        f"({expected_hyb} at resid {args.resid}, {len(out_res)} residues total)"
    )

    if args.complex_chain_a and args.out_complex:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_complex)), exist_ok=True)
        with open(args.out_complex, "w") as fc:
            serial = _write_chain_lines(fc, args.complex_chain_a, "A", 1)
            fc.write("TER\n")
            _write_chain_lines(fc, args.out_pdb, "B", serial)
            fc.write("TER\nEND\n")
        print(f"Wrote merged complex hybrid PDB: {args.out_complex}")


# --- Pure-Python GROMACS topology parser & audit ---

def _strip_comment(line):
    idx = line.find(";")
    return (line[:idx] if idx >= 0 else line).strip()


def _iter_top_lines(path, seen=None):
    """Yield (source_path, stripped_line) expanding local #include directives."""
    if seen is None:
        seen = set()
    abspath = os.path.abspath(path)
    if not os.path.isfile(abspath):
        return
    base = os.path.dirname(abspath)
    with open(abspath, "r") as fh:
        for raw in fh:
            line = _strip_comment(raw)
            if not line:
                continue
            m = re.match(r'^#include\s+"([^"]+)"', line)
            if m:
                inc = m.group(1)
                # Only recurse into files present locally beside topol.top (skip system .ff includes)
                cand = inc if os.path.isabs(inc) else os.path.join(base, inc)
                if os.path.isfile(cand) and not cand.endswith(".ff/forcefield.itp"):
                    # Do not recurse into forcefield .ff directories or posre files
                    if ".ff" + os.sep not in cand and not os.path.basename(cand).startswith("posre"):
                        yield from _iter_top_lines(cand, seen)
                continue
            yield abspath, line


def _parse_molecules_atoms(top_path):
    """Parse [ moleculetype ], [ atoms ], and [ intermolecular_interactions ] from local .top/.itp."""
    molecules = {}
    cur_mol = None
    cur_sec = None
    has_intermol = False

    for _src, line in _iter_top_lines(top_path):
        if line.startswith("#"):
            continue
        sec_m = re.match(r'^\[\s*([^\]]+?)\s*\]$', line)
        if sec_m:
            cur_sec = sec_m.group(1).strip().lower()
            if cur_sec == "intermolecular_interactions":
                has_intermol = True
            continue
        parts = line.split()
        if cur_sec == "moleculetype" and len(parts) >= 1:
            cur_mol = parts[0]
            molecules[cur_mol] = {"atoms": [], "bonds": []}
        elif cur_sec == "atoms" and cur_mol is not None and len(parts) >= 8:
            # nr type resnr residue atom cgnr charge mass [typeB chargeB massB]
            atom = {
                "nr": int(parts[0]),
                "type": parts[1],
                "resnr": int(parts[2]),
                "resn": parts[3],
                "atom": parts[4],
                "qA": float(parts[6]),
                "mA": float(parts[7]),
                "has_B": len(parts) >= 11,
                "typeB": parts[8] if len(parts) >= 11 else parts[1],
                "qB": float(parts[9]) if len(parts) >= 11 else float(parts[6]),
                "mB": float(parts[10]) if len(parts) >= 11 else float(parts[7]),
            }
            molecules[cur_mol]["atoms"].append(atom)
        elif cur_sec == "bonds" and cur_mol is not None and len(parts) >= 2:
            if parts[0].isdigit() and parts[1].isdigit():
                molecules[cur_mol]["bonds"].append((int(parts[0]), int(parts[1])))

    return molecules, has_intermol


def _count_cys2_and_ss(mol):
    cys2_res = set()
    sg_atoms = {}
    for a in mol["atoms"]:
        if a["resn"] in ("CYS2", "CYX"):
            cys2_res.add(a["resnr"])
        if a["atom"] == "SG":
            sg_atoms[a["nr"]] = a["resnr"]
    ss_pairs = set()
    for i, j in mol["bonds"]:
        if i in sg_atoms and j in sg_atoms:
            r1, r2 = sorted((sg_atoms[i], sg_atoms[j]))
            ss_pairs.add((r1, r2))
    return sorted(cys2_res), sorted(ss_pairs)


def cmd_verify_topol(args):
    if not os.path.isfile(args.top):
        sys.exit(f"ERROR: Missing topology file: {args.top}")

    molecules, has_intermol = _parse_molecules_atoms(args.top)
    if not molecules:
        sys.exit(f"ERROR: No [ moleculetype ] entries parsed from {args.top}")

    if has_intermol:
        sys.exit("ERROR: Found forbidden [ intermolecular_interactions ] section in topology!")

    # Identify protein moleculetypes (exclude SOL, NA, CL, etc.)
    prot_names = [n for n in molecules if "protein" in n.lower()]
    if not prot_names:
        sys.exit(f"ERROR: No Protein moleculetype found (saw: {list(molecules.keys())})")

    print(f"Parsed protein moleculetypes: {prot_names}")

    if args.leg == "complex":
        if len(prot_names) != 2:
            sys.exit(f"ERROR: Expected 2 protein chains for complex leg, found {prot_names}")
        # Chain A is larger (218 res) or named *_chain_A; Chain B is 103 res or *_chain_B
        chain_a_name = next((n for n in prot_names if n.endswith("_A")), prot_names[0])
        chain_b_name = next((n for n in prot_names if n.endswith("_B")), prot_names[1])
        cys_a, ss_a = _count_cys2_and_ss(molecules[chain_a_name])
        print(f"  {chain_a_name}: {len(cys_a)} CYS2/CYX residues, {len(ss_a)} SG-SG disulfide bonds: {ss_a}")
        if len(ss_a) != args.expected_chain_a_ss:
            sys.exit(
                f"ERROR: Expected {args.expected_chain_a_ss} Chain A disulfides, found {len(ss_a)} ({ss_a})"
            )
        chain_b = molecules[chain_b_name]
    else:
        if len(prot_names) != 1:
            sys.exit(f"ERROR: Expected 1 protein chain for free leg, found {prot_names}")
        chain_b_name = prot_names[0]
        chain_b = molecules[chain_b_name]

    cys_b, ss_b = _count_cys2_and_ss(chain_b)
    print(f"  {chain_b_name}: {len(cys_b)} CYS2/CYX residues, {len(ss_b)} SG-SG disulfide bonds")
    if len(cys_b) != 0 or len(ss_b) != 0:
        sys.exit(f"ERROR: Chain B must have 0 disulfides, found CYS2={cys_b}, SS={ss_b}")

    # Check hybrid B-state atoms, dummy atoms, and mutated residue count
    hyb_res = {}
    dum_atoms = []
    qA_total = 0.0
    qB_total = 0.0
    for a in chain_b["atoms"]:
        qA_total += a["qA"]
        qB_total += a["qB"]
        if a["has_B"]:
            hyb_res.setdefault(a["resnr"], a["resn"])
        if a["type"].startswith("DUM_") or a["typeB"].startswith("DUM_"):
            dum_atoms.append((a["resnr"], a["resn"], a["atom"], a["type"], a["typeB"]))

    print(f"  Hybrid residues with B-state params: {hyb_res}")
    print(f"  Dummy atoms (DUM_*): {len(dum_atoms)}")
    print(f"  Chain B total charge: qA = {qA_total:+.6f}, qB = {qB_total:+.6f}, dq = {qB_total - qA_total:+.6f}")

    if len(hyb_res) != 1:
        sys.exit(f"ERROR: Expected exactly 1 hybrid residue in Chain B, found {hyb_res}")
    if len(dum_atoms) == 0:
        sys.exit("ERROR: Expected at least one DUM_* dummy atom in hybrid residue B-state!")
    if abs(qA_total - qB_total) >= 1e-3:
        sys.exit(f"ERROR: Charge neutrality violated! |qA - qB| = {abs(qA_total - qB_total):.6f} >= 1e-3")

    print("Topology audit PASSED.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_loc = sub.add_parser("locate_ff")
    p_loc.set_defaults(func=cmd_locate_ff)

    p_mut = sub.add_parser("mutate_chain_b")
    p_mut.add_argument("--in_pdb", required=True)
    p_mut.add_argument("--out_pdb", required=True)
    p_mut.add_argument("--resid", type=int, required=True)
    p_mut.add_argument("--wt_aa", required=True)
    p_mut.add_argument("--mut_aa", required=True)
    p_mut.add_argument("--ff", required=True)
    p_mut.add_argument("--complex_chain_a", default="")
    p_mut.add_argument("--out_complex", default="")
    p_mut.set_defaults(func=cmd_mutate_chain_b)

    p_ver = sub.add_parser("verify_topol")
    p_ver.add_argument("--top", required=True)
    p_ver.add_argument("--leg", choices=("free", "complex"), required=True)
    p_ver.add_argument("--expected_chain_a_ss", type=int, default=5)
    p_ver.set_defaults(func=cmd_verify_topol)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
