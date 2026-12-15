#!/usr/bin/env python3
"""Programmatically verify 8VDL Chain C -> AF3 Chain A residue mapping and Fab C7 contacts."""

from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from pathlib import Path

AA3 = {
    "ALA": "A",
    "CYS": "C",
    "ASP": "D",
    "GLU": "E",
    "PHE": "F",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LYS": "K",
    "LEU": "L",
    "MET": "M",
    "ASN": "N",
    "PRO": "P",
    "GLN": "Q",
    "ARG": "R",
    "SER": "S",
    "THR": "T",
    "VAL": "V",
    "TRP": "W",
    "TYR": "Y",
}

EXPECTED_OFFSET = -467  # af3_chain_a_pos = vdl_chain_c_resnum + EXPECTED_OFFSET
DESIGN_WINDOW_VDL = list(range(651, 671))
DESIGN_WINDOW_SEQ = "FDSFFFQVIYKFNEGEAKWN"
CORE_TRIAD_VDL = {655: "F", 656: "F", 666: "E"}
EB_EBS_MOTIF_VDL = list(range(648, 679))
EB_EBS_MOTIF_SEQ = "NDLFDSFFFQVIYKFNEGEAKWNELKENLKK"
C7_EPITOPE_VDL = [652, 653, 655, 656, 657, 659, 660, 661, 666, 667, 669, 670, 673]
STREP_TAG = "RTGWSHPQFEK"


def read_single_fasta(path: Path) -> tuple[str, str]:
    header = None
    chunks: list[str] = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                raise ValueError(f"Expected 1 FASTA record in {path}, found multiple")
            header = line[1:].strip().split()[0]
        else:
            chunks.append(line)
    if header is None or not chunks:
        raise ValueError(f"No FASTA record in {path}")
    return header, "".join(chunks).upper()


def parse_8vdl_pdb(path: Path) -> dict:
    """Parse header metadata, Chain C SEQRES, resolved atoms, Fab H/L heavy atoms, and HETATMs."""
    header_date = ""
    release_date = ""
    resolution_a = None
    seqres_c: list[str] = []
    dbref_c = None
    c_ca: dict[int, str] = {}
    c_heavy: dict[int, list[tuple[float, float, float]]] = {}
    fab_heavy: list[tuple[float, float, float]] = []
    zn_counts: Counter[str] = Counter()

    for line in path.read_text().splitlines():
        rec = line[:6].strip()
        if rec == "HEADER":
            header_date = line[50:59].strip()
        elif rec == "REVDAT" and line[7:10].strip() == "1":
            release_date = line[13:22].strip()
        elif line.startswith("REMARK   2 RESOLUTION."):
            parts = line.split()
            for tok in parts[3:]:
                try:
                    resolution_a = float(tok)
                    break
                except ValueError:
                    continue
        elif rec == "DBREF" and line[12] == "C":
            dbref_c = (int(line[14:18]), int(line[20:24]))
        elif rec == "SEQRES" and line[11] == "C":
            seqres_c.extend(AA3.get(tok, "X") for tok in line[19:70].split())
        elif rec == "ATOM":
            ch = line[21]
            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if elem == "H" or (not elem and atom_name.startswith("H")):
                continue
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if ch == "C":
                resnum = int(line[22:26])
                aa = AA3.get(resname)
                if aa is None:
                    raise ValueError(f"Non-standard residue {resname} at C:{resnum}")
                c_heavy.setdefault(resnum, []).append(xyz)
                if atom_name == "CA":
                    c_ca[resnum] = aa
            elif ch in ("H", "L"):
                fab_heavy.append(xyz)
        elif rec == "HETATM":
            if line[17:20].strip() == "ZN":
                zn_counts[line[21]] += 1

    return {
        "header_date": header_date,
        "release_date": release_date,
        "resolution_a": resolution_a,
        "dbref_c_range": dbref_c,
        "seqres_c": "".join(seqres_c),
        "c_ca": c_ca,
        "c_heavy": c_heavy,
        "fab_heavy": fab_heavy,
        "zn_counts": dict(zn_counts),
    }


def parse_8vdl_cif(path: Path) -> dict:
    """Minimal mmCIF fallback parser for 8VDL Chain C and Fab H/L."""
    cols: dict[str, int] = {}
    in_loop = in_data = False
    c_ca: dict[int, str] = {}
    c_heavy: dict[int, list[tuple[float, float, float]]] = {}
    fab_heavy: list[tuple[float, float, float]] = []
    zn_counts: Counter[str] = Counter()

    for line in path.read_text().splitlines():
        if line.startswith("_atom_site."):
            if not in_loop:
                in_loop, cols = True, {}
            cols[line.strip().split(".", 1)[1].split()[0]] = len(cols)
            continue
        if in_loop and not in_data:
            if not line.strip() or line.startswith("#"):
                continue
            in_data = True
        if in_data:
            if line.startswith("#") or line.startswith("_") or line.startswith("loop_"):
                break
            f = line.split()
            if len(f) <= cols.get("Cartn_z", 0):
                continue
            group = f[cols["group_PDB"]]
            ch = f[cols["auth_asym_id"]]
            comp = f[cols["label_comp_id"]]
            if group == "HETATM" and comp == "ZN":
                zn_counts[ch] += 1
                continue
            if group != "ATOM":
                continue
            elem = f[cols["type_symbol"]] if "type_symbol" in cols else ""
            if elem == "H":
                continue
            xyz = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]]))
            if ch == "C":
                resnum = int(f[cols["auth_seq_id"]])
                aa = AA3.get(comp)
                if aa is None:
                    raise ValueError(f"Non-standard residue {comp} at C:{resnum}")
                c_heavy.setdefault(resnum, []).append(xyz)
                if f[cols["label_atom_id"]] == "CA":
                    c_ca[resnum] = aa
            elif ch in ("H", "L"):
                fab_heavy.append(xyz)

    return {
        "header_date": "",
        "release_date": "",
        "resolution_a": None,
        "dbref_c_range": None,
        "seqres_c": "",
        "c_ca": c_ca,
        "c_heavy": c_heavy,
        "fab_heavy": fab_heavy,
        "zn_counts": dict(zn_counts),
    }


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--cif", type=Path, default=None, help="Optional 8VDL.cif override")
    ap.add_argument("--target_fasta", type=Path, default=base_dir / "inputs" / "target_cidra1_4.fasta")
    ap.add_argument("--out_json", type=Path, default=base_dir / "inputs" / "residue_map.json")
    ap.add_argument("--fab_cutoff", type=float, default=4.5)
    args = ap.parse_args()

    target_id, target_seq = read_single_fasta(args.target_fasta)
    vdl = parse_8vdl_cif(args.cif) if args.cif else parse_8vdl_pdb(args.crystal_pdb)

    # 1. Verify Chain C SEQRES if PDB was used
    seqres_c = vdl["seqres_c"]
    if seqres_c:
        assert len(seqres_c) == 164, f"Expected 8VDL Chain C SEQRES length 164, got {len(seqres_c)}"
        assert seqres_c.endswith(STREP_TAG), f"Expected C-terminal Strep-tag {STREP_TAG}, got {seqres_c[-15:]}"
        native_c = seqres_c[: -len(STREP_TAG)]
        assert len(native_c) == 153
        seqres_start = vdl["dbref_c_range"][0] if vdl["dbref_c_range"] else 567
        assert seqres_start == 567, f"Expected DBREF start 567, got {seqres_start}"
        for idx, aa in enumerate(native_c):
            vdl_pos = seqres_start + idx
            af3_pos = vdl_pos + EXPECTED_OFFSET
            assert 1 <= af3_pos <= len(target_seq), f"AF3 pos out of range: {af3_pos}"
            assert target_seq[af3_pos - 1] == aa, (
                f"SEQRES mismatch at 8VDL {vdl_pos} -> AF3 {af3_pos}: {aa} vs {target_seq[af3_pos - 1]}"
            )

    # 2. Verify all 76 resolved ATOM CA residues in 8VDL Chain C
    c_ca = vdl["c_ca"]
    assert len(c_ca) == 76, f"Expected 76 resolved CA atoms in 8VDL Chain C, got {len(c_ca)}"
    resolved_vdl_to_af3: dict[str, int] = {}
    for vdl_pos in sorted(c_ca):
        af3_pos = vdl_pos + EXPECTED_OFFSET
        aa_crystal = c_ca[vdl_pos]
        aa_af3 = target_seq[af3_pos - 1]
        assert aa_crystal == aa_af3, (
            f"ATOM CA mismatch at 8VDL C:{vdl_pos} ({aa_crystal}) vs AF3 A:{af3_pos} ({aa_af3})"
        )
        resolved_vdl_to_af3[str(vdl_pos)] = af3_pos

    # 3. Assert design window 651-670
    dw_af3 = [r + EXPECTED_OFFSET for r in DESIGN_WINDOW_VDL]
    dw_crystal_seq = "".join(c_ca[r] for r in DESIGN_WINDOW_VDL)
    dw_af3_seq = "".join(target_seq[p - 1] for p in dw_af3)
    assert dw_crystal_seq == DESIGN_WINDOW_SEQ, f"Crystal 651-670 mismatch: {dw_crystal_seq}"
    assert dw_af3_seq == DESIGN_WINDOW_SEQ, f"AF3 184-203 mismatch: {dw_af3_seq}"

    # 4. Assert core conserved triad F655, F656, E666
    core_triad_af3 = {}
    for vdl_pos, expected_aa in CORE_TRIAD_VDL.items():
        af3_pos = vdl_pos + EXPECTED_OFFSET
        assert c_ca[vdl_pos] == expected_aa
        assert target_seq[af3_pos - 1] == expected_aa
        core_triad_af3[str(vdl_pos)] = {"af3_pos": af3_pos, "aa": expected_aa}

    # 5. Assert EB/EBS helix-kinked-helix motif 648-678 (31/31 resolved)
    eb_af3 = [r + EXPECTED_OFFSET for r in EB_EBS_MOTIF_VDL]
    eb_crystal_seq = "".join(c_ca[r] for r in EB_EBS_MOTIF_VDL)
    eb_af3_seq = "".join(target_seq[p - 1] for p in eb_af3)
    assert eb_crystal_seq == EB_EBS_MOTIF_SEQ, f"Crystal 648-678 mismatch: {eb_crystal_seq}"
    assert eb_af3_seq == EB_EBS_MOTIF_SEQ, f"AF3 181-211 mismatch: {eb_af3_seq}"

    # 6. Assert collaborator Fab C7 epitope residues and direct coordinate contact verification
    c7_af3 = [r + EXPECTED_OFFSET for r in C7_EPITOPE_VDL]
    c7_crystal_aas = [c_ca[r] for r in C7_EPITOPE_VDL]
    c7_af3_aas = [target_seq[p - 1] for p in c7_af3]
    assert c7_crystal_aas == c7_af3_aas

    c_heavy = vdl["c_heavy"]
    fab_heavy = vdl["fab_heavy"]
    fab_contacts_45 = []
    c7_min_dists = {}
    for r in sorted(c_heavy):
        md = min(math.dist(a, b) for a in c_heavy[r] for b in fab_heavy)
        if md <= args.fab_cutoff:
            fab_contacts_45.append(r)
        if r in C7_EPITOPE_VDL:
            c7_min_dists[str(r)] = round(md, 3)

    assert fab_contacts_45 == C7_EPITOPE_VDL, (
        f"Fab C7 contacts (<={args.fab_cutoff} A) {fab_contacts_45} != expected {C7_EPITOPE_VDL}"
    )

    payload = {
        "target_id": target_id,
        "target_length": len(target_seq),
        "target_hb3var03_range": [468, 719],
        "vdl_to_af3_offset": EXPECTED_OFFSET,
        "crystal_source": str(args.cif or args.crystal_pdb),
        "crystal_header_date": vdl["header_date"],
        "crystal_release_date": vdl["release_date"],
        "crystal_resolution_a": vdl["resolution_a"],
        "crystal_zn_counts": vdl["zn_counts"],
        "n_resolved_chain_c": len(c_ca),
        "resolved_vdl_to_af3": resolved_vdl_to_af3,
        "eb_ebs_motif": {
            "vdl_range": [648, 678],
            "af3_range": [181, 211],
            "sequence": EB_EBS_MOTIF_SEQ,
            "vdl_resnums": EB_EBS_MOTIF_VDL,
            "af3_resnums": eb_af3,
        },
        "design_window": {
            "vdl_range": [651, 670],
            "af3_range": [184, 203],
            "sequence": DESIGN_WINDOW_SEQ,
            "vdl_resnums": DESIGN_WINDOW_VDL,
            "af3_resnums": dw_af3,
        },
        "core_triad": core_triad_af3,
        "c7_epitope": {
            "vdl_resnums": C7_EPITOPE_VDL,
            "af3_resnums": c7_af3,
            "aas": c7_af3_aas,
            "fab_contact_cutoff_a": args.fab_cutoff,
            "vdl_min_dist_to_fab_c7": c7_min_dists,
        },
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"Verified 8VDL ({vdl['release_date']}, {vdl['resolution_a']} A) vs {target_id} ({len(target_seq)} aa)")
    print(f"  Offset: AF3 Chain A = 8VDL Chain C {EXPECTED_OFFSET} (76/76 resolved CA match; 153/153 native SEQRES match)")
    print(f"  Design window 651-670 -> AF3 184-203: {dw_af3_seq}")
    print(f"  Core triad F655/F656/E666 -> AF3 188/189/199: {[core_triad_af3[str(k)]['af3_pos'] for k in (655, 656, 666)]}")
    print(f"  EB/EBS motif 648-678 -> AF3 181-211: {len(eb_af3)}/31 resolved")
    print(f"  Fab C7 epitope (<={args.fab_cutoff} A in 8VDL): {len(C7_EPITOPE_VDL)}/13 verified -> AF3 {c7_af3}")
    print(f"Wrote {args.out_json}")


if __name__ == "__main__":
    main()
