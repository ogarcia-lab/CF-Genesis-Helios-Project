#!/usr/bin/env python3
"""Quantify atom-level MD interaction occupancies and pose dynamics across the 5 systems.

Pure Python 3 standard library. Reads multi-model protein PDB trajectories exported via
`gmx trjconv -pbc mol -center` (or single-frame PDBs for smoke tests), computes atom-level
interaction chemistry (hydrophobic carbon packing, charged salt bridges, sidechain and
backbone hydrogen bonds) across the HB3VAR03 CIDRalpha1.4 EB/EBS pocket, measures binder
RMSD in the 648-678 EB/EBS frame, and tracks folded-core vs. N-terminal overhang contacts.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent.parent / "af3_callouts38_8vdl" / "scripts"))
import struct_utils  # noqa: E402

Point3 = tuple[float, float, float]

# HB3VAR03 numbering for key target regions
EB_EBS_HB3_RANGE = range(648, 679)
DESIGN_WINDOW_HB3 = set(range(651, 671))
CORE_TRIAD_HB3 = (655, 656, 666)
KEY_REPORT_HB3 = (648, 650, 651, 652, 653, 654, 655, 656, 657, 658, 659, 660, 661, 662, 663, 666, 667, 669, 670, 673)

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "CYS2": "C", "CYX": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

POS_SIDECHAIN_N = {
    "LYS": {"NZ"},
    "ARG": {"NE", "NH1", "NH2"},
    "HIP": {"ND1", "NE2"},
}
NEG_SIDECHAIN_O = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}
BACKBONE_POLAR = {"N", "O", "OXT", "OC1", "OC2"}

# Strictly nonpolar/aromatic carbons of hydrophobic sidechains (avoids labeling Lys/Glu/Asp methylenes as hydrophobic).
HYDROPHOBIC_SIDECHAIN_C = {
    "ALA": {"CB"},
    "VAL": {"CB", "CG1", "CG2"},
    "LEU": {"CB", "CG", "CD1", "CD2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"},
    "MET": {"CB", "CG", "CE"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CB", "CG", "CD1", "CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2"},
    "PRO": {"CB", "CG", "CD"},
}

HBOND_CUTOFF = 3.5
SALT_CUTOFF = 4.0
HYDROPHOBIC_CUTOFF = 4.2
HEAVY_CUTOFF = 4.5


def parse_pdb_models(
    pdb_path: Path,
    chain_a_len: int,
) -> list[dict[str, dict[int, tuple[str, list[tuple[str, Point3]]]]]]:
    """Parse single- or multi-MODEL PDB into [{chain: {resseq: (resname, [(atom, xyz), ...])}}, ...].

    If PDB chain IDs are missing (for example after `gmx trjconv`), splits residues by atom order:
    first `chain_a_len` residues -> Chain A, remaining protein residues -> Chain B.
    """
    frames: list[dict[str, dict[int, tuple[str, list[tuple[str, Point3]]]]]] = []
    cur: dict[str, dict[int, tuple[str, list[tuple[str, Point3]]]]] = {}
    saw_model = False
    seq_counter = 0
    prev_raw_key: tuple[str, int] | None = None

    def _flush_frame() -> None:
        nonlocal cur, seq_counter, prev_raw_key
        if cur:
            frames.append(cur)
        cur = {}
        seq_counter = 0
        prev_raw_key = None

    for line in pdb_path.read_text().splitlines():
        if line.startswith("MODEL"):
            saw_model = True
            _flush_frame()
            continue
        if line.startswith("ENDMDL"):
            _flush_frame()
            continue
        if not line.startswith("ATOM"):
            continue
        atom_name = line[12:16].strip()
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if elem == "H" or atom_name.startswith("H") or (len(atom_name) >= 2 and atom_name[0].isdigit() and atom_name[1] == "H"):
            continue
        resname = line[17:20].strip()
        raw_cid = line[21].strip()
        raw_rid = int(line[22:26])
        raw_key = (raw_cid, raw_rid)
        if raw_key != prev_raw_key:
            seq_counter += 1
            prev_raw_key = raw_key
        if raw_cid in ("A", "B"):
            cid = raw_cid
            rid = raw_rid
        else:
            if seq_counter <= chain_a_len:
                cid = "A"
                rid = seq_counter
            else:
                cid = "B"
                rid = seq_counter - chain_a_len
        xyz: Point3 = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        cmap = cur.setdefault(cid, {})
        if rid not in cmap:
            cmap[rid] = (resname, [])
        cmap[rid][1].append((atom_name, xyz))

    if cur or not saw_model:
        _flush_frame()
    if not frames:
        raise ValueError(f"No ATOM frames parsed from {pdb_path}")
    return frames


def _classify_atom(resname: str, atom_name: str) -> str:
    if atom_name in POS_SIDECHAIN_N.get(resname, ()):
        return "pos_n"
    if atom_name in NEG_SIDECHAIN_O.get(resname, ()):
        return "neg_o"
    if atom_name in HYDROPHOBIC_SIDECHAIN_C.get(resname, ()):
        return "hyd_c"
    if atom_name.startswith(("N", "O")):
        return "bb_no" if atom_name in BACKBONE_POLAR else "sc_no"
    return "other"


def _analyze_frame(
    frame: dict[str, dict[int, tuple[str, list[tuple[str, Point3]]]]],
    hb3_offset: int,
    ref_eb_ca: dict[int, Point3],
    ref_b_ca: dict[int, Point3],
) -> dict[str, object]:
    """Compute residue-level chemical contacts and aligned binder RMSD on one frame."""
    ca_a = {
        rid + hb3_offset: xyz
        for rid, (_, alist) in frame["A"].items()
        for an, xyz in alist
        if an == "CA"
    }
    ca_b = {
        rid: xyz
        for rid, (_, alist) in frame["B"].items()
        for an, xyz in alist
        if an == "CA"
    }

    # Align frame Chain A EB/EBS (HB3 648-678) onto frame 0 reference
    common_eb = sorted(set(ref_eb_ca) & set(ca_a))
    r_mat, t_vec, eb_rmsd = struct_utils.kabsch_align(
        [ca_a[r] for r in common_eb],
        [ref_eb_ca[r] for r in common_eb],
    )
    common_b = sorted(set(ref_b_ca) & set(ca_b))
    b_aligned = struct_utils.apply_transform([ca_b[r] for r in common_b], r_mat, t_vec)
    binder_rmsd = struct_utils.direct_rmsd(b_aligned, [ref_b_ca[r] for r in common_b])

    # Pre-bucket Chain B residues with spatial bounding spheres for fast screening
    b_entries: list[tuple[int, str, list[tuple[str, str, Point3]], Point3]] = []
    for rb, (rnb, balist) in sorted(frame["B"].items()):
        tagged_b = [(an, _classify_atom(rnb, an), xyz) for an, xyz in balist]
        cx = sum(x[2][0] for x in tagged_b) / len(tagged_b)
        cy = sum(x[2][1] for x in tagged_b) / len(tagged_b)
        cz = sum(x[2][2] for x in tagged_b) / len(tagged_b)
        b_entries.append((rb, rnb, tagged_b, (cx, cy, cz)))

    res_flags: dict[int, dict[str, object]] = {}
    core_contact_count = 0
    tail_contact_count = 0
    min_dist_hb3: dict[int, float] = {r: math.inf for r in (652, 655, 656, 666)}
    k73_d652_min2 = math.inf

    for ra, (rna, aalist) in sorted(frame["A"].items()):
        hb3 = ra + hb3_offset
        is_tracked = hb3 in min_dist_hb3
        tagged_a = [(an, _classify_atom(rna, an), xyz) for an, xyz in aalist]
        ax_c = (
            sum(x[2][0] for x in tagged_a) / len(tagged_a),
            sum(x[2][1] for x in tagged_a) / len(tagged_a),
            sum(x[2][2] for x in tagged_a) / len(tagged_a),
        )

        has_hyd = False
        has_salt = False
        has_hb_sc = False
        has_hb_bb = False
        has_any = False
        partners: set[tuple[int, str]] = set()
        res_min_d2 = math.inf

        for rb, rnb, tagged_b, bx_c in b_entries:
            if not is_tracked and math.dist(ax_c, bx_c) > 22.0:
                continue
            pair_any = False
            for an, ca, ax in tagged_a:
                for bn, cb, bx in tagged_b:
                    dx = ax[0] - bx[0]
                    dy = ax[1] - bx[1]
                    dz = ax[2] - bx[2]
                    d2 = dx * dx + dy * dy + dz * dz
                    if is_tracked and d2 < res_min_d2:
                        res_min_d2 = d2
                    if hb3 == 652 and rb == 73 and ca == "neg_o" and cb == "pos_n" and d2 < k73_d652_min2:
                        k73_d652_min2 = d2
                    if d2 > HEAVY_CUTOFF * HEAVY_CUTOFF:
                        continue
                    d = math.sqrt(d2)
                    if d < HEAVY_CUTOFF:
                        has_any = True
                        pair_any = True
                    if d < HYDROPHOBIC_CUTOFF and ca == "hyd_c" and cb == "hyd_c":
                        has_hyd = True
                    is_salt_pair = (ca == "pos_n" and cb == "neg_o") or (ca == "neg_o" and cb == "pos_n")
                    if d < SALT_CUTOFF and is_salt_pair:
                        has_salt = True
                    elif d < HBOND_CUTOFF and ca in ("sc_no", "bb_no", "pos_n", "neg_o") and cb in ("sc_no", "bb_no", "pos_n", "neg_o"):
                        if ca == "bb_no" or cb == "bb_no":
                            has_hb_bb = True
                        else:
                            has_hb_sc = True
            if pair_any:
                partners.add((rb, AA3_TO_1.get(rnb, "X")))

        if is_tracked:
            min_dist_hb3[hb3] = math.sqrt(res_min_d2)
        if has_any:
            if hb3 <= 501 and hb3 >= 468:
                tail_contact_count += 1
            elif hb3 >= 502:
                core_contact_count += 1
            res_flags[hb3] = {
                "aa": AA3_TO_1.get(rna, "X"),
                "hyd": has_hyd,
                "salt": has_salt,
                "hb_sc": has_hb_sc,
                "hb_bb": has_hb_bb,
                "any": has_any,
                "partners": partners,
            }

    return {
        "eb_rmsd": eb_rmsd,
        "binder_rmsd": binder_rmsd,
        "core_contacts": core_contact_count,
        "tail_contacts": tail_contact_count,
        "min_dist": min_dist_hb3,
        "k73_d652_min": math.sqrt(k73_d652_min2) if math.isfinite(k73_d652_min2) else math.inf,
        "res_flags": res_flags,
    }


def analyze_system(
    sys_id: str,
    design_id: str,
    callout_group: str,
    pdb_path: Path,
    antigen_len: int,
    hb3_offset: int,
    discard_frac: float,
    discard_frames: int | None,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Analyze one MD or static PDB trajectory and return (summary_row, residue_rows)."""
    frames = parse_pdb_models(pdb_path, chain_a_len=antigen_len)
    n_total = len(frames)
    n_skip = discard_frames if discard_frames is not None else int(round(n_total * discard_frac))
    if n_skip >= n_total:
        n_skip = 0
    used_frames = frames[n_skip:]

    ref_eb_ca = {
        rid + hb3_offset: xyz
        for rid, (_, alist) in frames[0]["A"].items()
        if (rid + hb3_offset) in EB_EBS_HB3_RANGE
        for an, xyz in alist
        if an == "CA"
    }
    ref_b_ca = {
        rid: xyz
        for rid, (_, alist) in frames[0]["B"].items()
        for an, xyz in alist
        if an == "CA"
    }

    frame_stats_all = [_analyze_frame(fr, hb3_offset, ref_eb_ca, ref_b_ca) for fr in frames]
    frame_stats = frame_stats_all[n_skip:]
    n_used = len(frame_stats)

    # Aggregate residue occupancies across used frames
    res_meta: dict[int, str] = {}
    for rid, (rname, _) in frames[0]["A"].items():
        res_meta[rid + hb3_offset] = AA3_TO_1.get(rname, "X")

    occ_counts: dict[int, dict[str, int]] = {}
    partner_counts: dict[int, dict[str, int]] = {}
    for st in frame_stats:
        rflags: dict[int, dict[str, object]] = st["res_flags"]  # type: ignore[assignment]
        for hb3, info in rflags.items():
            d = occ_counts.setdefault(hb3, {"hyd": 0, "salt": 0, "hb_sc": 0, "hb_bb": 0, "any": 0})
            for k in ("hyd", "salt", "hb_sc", "hb_bb", "any"):
                if info[k]:
                    d[k] += 1
            pc = partner_counts.setdefault(hb3, {})
            for rb, aa1 in info["partners"]:  # type: ignore[attr-defined]
                lbl = f"{aa1}{rb}"
                pc[lbl] = pc.get(lbl, 0) + 1

    report_hb3s = sorted(
        set(KEY_REPORT_HB3)
        | {hb3 for hb3, c in occ_counts.items() if hb3 >= 502 and (c["any"] / n_used) >= 0.10}
    )
    occ_rows: list[dict[str, object]] = []
    for hb3 in report_hb3s:
        c = occ_counts.get(hb3, {"hyd": 0, "salt": 0, "hb_sc": 0, "hb_bb": 0, "any": 0})
        pc = partner_counts.get(hb3, {})
        top_p = "; ".join(
            f"{lbl}({cnt / n_used:.2f})"
            for lbl, cnt in sorted(pc.items(), key=lambda x: (-x[1], x[0]))[:3]
        )
        occ_rows.append(
            {
                "sys_id": sys_id,
                "design_id": design_id,
                "hb3_resid": hb3,
                "pepseq_resid": hb3 - 467,
                "aa": res_meta.get(hb3, "?"),
                "in_design_window": int(hb3 in DESIGN_WINDOW_HB3),
                "in_triad": int(hb3 in CORE_TRIAD_HB3),
                "n_frames_used": n_used,
                "any_contact_occ": round(c["any"] / n_used, 3),
                "hydrophobic_occ": round(c["hyd"] / n_used, 3),
                "salt_bridge_occ": round(c["salt"] / n_used, 3),
                "hbond_sc_occ": round(c["hb_sc"] / n_used, 3),
                "hbond_bb_occ": round(c["hb_bb"] / n_used, 3),
                "top_binder_partners": top_p,
            }
        )

    b_rmsds = [float(st["binder_rmsd"]) for st in frame_stats]  # type: ignore[arg-type]
    eb_rmsds = [float(st["eb_rmsd"]) for st in frame_stats]  # type: ignore[arg-type]
    n_tail = max(1, n_total // 4)
    start_slice = frame_stats_all[:n_tail]
    end_slice = frame_stats_all[-n_tail:]

    d_652 = [float(st["min_dist"][652]) for st in frame_stats]  # type: ignore[index]
    d_655 = [float(st["min_dist"][655]) for st in frame_stats]  # type: ignore[index]
    d_656 = [float(st["min_dist"][656]) for st in frame_stats]  # type: ignore[index]
    d_666 = [float(st["min_dist"][666]) for st in frame_stats]  # type: ignore[index]
    k73_occ = sum(1 for st in frame_stats if float(st["k73_d652_min"]) < SALT_CUTOFF) / n_used

    summary = {
        "sys_id": sys_id,
        "design_id": design_id,
        "callout_group": callout_group,
        "n_frames_total": n_total,
        "n_frames_used": n_used,
        "binder_ca_rmsd_mean": round(struct_utils.mean(b_rmsds), 3),
        "binder_ca_rmsd_sd": round(struct_utils.stdev(b_rmsds), 3),
        "binder_ca_rmsd_max": round(max(b_rmsds), 3),
        "eb_ebs_ca_rmsd_mean": round(struct_utils.mean(eb_rmsds), 3),
        "core_contacts_start": round(struct_utils.mean([float(st["core_contacts"]) for st in start_slice]), 2),
        "core_contacts_end": round(struct_utils.mean([float(st["core_contacts"]) for st in end_slice]), 2),
        "tail_contacts_start": round(struct_utils.mean([float(st["tail_contacts"]) for st in start_slice]), 2),
        "tail_contacts_end": round(struct_utils.mean([float(st["tail_contacts"]) for st in end_slice]), 2),
        "d652_occ": occ_counts.get(652, {}).get("any", 0) / n_used,
        "f655_occ": occ_counts.get(655, {}).get("any", 0) / n_used,
        "f656_occ": occ_counts.get(656, {}).get("any", 0) / n_used,
        "e666_occ": occ_counts.get(666, {}).get("any", 0) / n_used,
        "d652_salt_occ": round(occ_counts.get(652, {}).get("salt", 0) / n_used, 3),
        "f655_hyd_occ": round(occ_counts.get(655, {}).get("hyd", 0) / n_used, 3),
        "f656_hyd_occ": round(occ_counts.get(656, {}).get("hyd", 0) / n_used, 3),
        "e666_salt_occ": round(occ_counts.get(666, {}).get("salt", 0) / n_used, 3),
        "e666_hb_sc_occ": round(occ_counts.get(666, {}).get("hb_sc", 0) / n_used, 3),
        "k73_d652_salt_occ": round(k73_occ, 3),
        "d652_min_dist_mean": round(struct_utils.mean(d_652), 2),
        "f655_min_dist_mean": round(struct_utils.mean(d_655), 2),
        "f656_min_dist_mean": round(struct_utils.mean(d_656), 2),
        "e666_min_dist_mean": round(struct_utils.mean(d_666), 2),
    }
    return summary, occ_rows


def write_report(summaries: list[dict[str, object]], occ_rows: list[dict[str, object]], out_md: Path) -> None:
    lines = [
        "# MD Ensemble Chemical Interaction Analysis",
        "",
        "Atom-level interaction occupancies use heavy-atom cutoffs: hydrophobic carbon packing (< 4.2 A over nonpolar/aromatic carbons of A, V, L, I, M, F, W, Y, P), oppositely charged salt bridges (< 4.0 A between Lys/Arg sidechain N and Asp/Glu carboxylate O), and hydrogen-bond donor/acceptor heavy-atom proximity (< 3.5 A excluding salt bridges). Binder CA RMSD is computed after Kabsch superposition onto HB3VAR03 EB/EBS residues 648-678.",
        "",
        "## System Stability and Triad Summary",
        "",
        "| System | Design | Frames | Binder RMSD (A) | Core contacts (start -> end) | Tail 468-501 (start -> end) | D652 salt | F655 hyd | F656 hyd | E666 salt / HB_sc |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for s in summaries:
        lines.append(
            f"| `{s['sys_id']}` | `{s['design_id']}` | {s['n_frames_used']}/{s['n_frames_total']} | "
            f"{s['binder_ca_rmsd_mean']} +/- {s['binder_ca_rmsd_sd']} | "
            f"{s['core_contacts_start']} -> {s['core_contacts_end']} | "
            f"{s['tail_contacts_start']} -> {s['tail_contacts_end']} | "
            f"{s['d652_salt_occ']:.2f} | {s['f655_hyd_occ']:.2f} | {s['f656_hyd_occ']:.2f} | "
            f"{s['e666_salt_occ']:.2f} / {s['e666_hb_sc_occ']:.2f} |"
        )
    lines.extend(["", "## Key Conserved Pocket Residue Occupancies (D652, F655, F656, E666)", ""])
    lines.append("| System | HB3 Residue | Any (<4.5 A) | Hyd (<4.2 A) | Salt (<4.0 A) | HB_sc (<3.5 A) | HB_bb (<3.5 A) | Top binder partners |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---|")
    for r in occ_rows:
        if int(r["hb3_resid"]) in (652, 655, 656, 666):  # type: ignore[arg-type]
            lines.append(
                f"| `{r['sys_id']}` | `{r['aa']}{r['hb3_resid']}` (A{r['pepseq_resid']}) | "
                f"{r['any_contact_occ']:.2f} | {r['hydrophobic_occ']:.2f} | {r['salt_bridge_occ']:.2f} | "
                f"{r['hbond_sc_occ']:.2f} | {r['hbond_bb_occ']:.2f} | {r['top_binder_partners']} |"
            )
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text("\n".join(lines) + "\n")


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, default=base_dir / "inputs" / "systems_pepseq4.csv")
    ap.add_argument("--systems_root", type=Path, default=base_dir)
    ap.add_argument("--pdb_rel", type=str, default="02-MD/prod_protein_201f.pdb")
    ap.add_argument("--out_dir", type=Path, default=base_dir / "06_metrics")
    ap.add_argument("--discard_frac", type=float, default=0.10)
    ap.add_argument("--discard_frames", type=int, default=None)
    ap.add_argument(
        "--extra_manifest",
        type=Path,
        nargs="*",
        default=[base_dir / "inputs" / "system_native5.csv"],
    )
    args = ap.parse_args()

    manifest_rows = list(csv.DictReader(args.manifest.open(newline="")))
    for em in args.extra_manifest:
        if em.exists():
            manifest_rows.extend(csv.DictReader(em.open(newline="")))

    summaries: list[dict[str, object]] = []
    all_occ_rows: list[dict[str, object]] = []
    for row in manifest_rows:
        sys_id = row["sys_id"]
        pdb_path = args.systems_root / sys_id / args.pdb_rel
        if not pdb_path.exists():
            print(f"Skipping {sys_id}: missing {pdb_path}")
            continue
        summary, occ_rows = analyze_system(
            sys_id=sys_id,
            design_id=row["design_id"],
            callout_group=row["callout_group"],
            pdb_path=pdb_path,
            antigen_len=int(row["antigen_len"]),
            hb3_offset=int(row["hb3_offset"]),
            discard_frac=args.discard_frac,
            discard_frames=args.discard_frames,
        )
        summaries.append(summary)
        all_occ_rows.extend(occ_rows)

    if not summaries:
        raise SystemExit(f"No trajectory PDBs found under {args.systems_root}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    sum_csv = args.out_dir / "md_stability_summary.csv"
    with sum_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summaries[0].keys()))
        w.writeheader()
        w.writerows(summaries)

    occ_csv = args.out_dir / "md_interaction_occupancies.csv"
    with occ_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_occ_rows[0].keys()))
        w.writeheader()
        w.writerows(all_occ_rows)

    rep_md = args.out_dir / "md_interaction_report.md"
    write_report(summaries, all_occ_rows, rep_md)
    print(f"Analyzed {len(summaries)} systems -> {sum_csv}, {occ_csv}, {rep_md}")


if __name__ == "__main__":
    main()
