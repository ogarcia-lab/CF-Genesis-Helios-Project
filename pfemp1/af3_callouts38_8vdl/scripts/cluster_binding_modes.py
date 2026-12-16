#!/usr/bin/env python3
"""Compute 8VDL-frame convergence, per-residue antigen pLDDT, and core vs. N-terminal tail contacts for the 38 callouts.

The 252-residue PepSeq target construct (cidra1-4-hb3var03-hb3, HB3VAR03 468-719) includes an
upstream 34-residue N-terminal tail and PPGD linker (Chain A 1-34, HB3VAR03 468-501) ahead of the
folded CIDRalpha1.4 helical domain (Chain A 35-252, HB3VAR03 502-719). Rather than mixing two
dimensionality-reduction coordinates that are dominated by where AlphaFold3 parks that upstream
tail, this script computes direct physical observables in the crystal 8VDL coordinate frame:

1. Per-residue Chain A CA pLDDT percentiles (min, Q25, median, Q75, max) across all 38 complexes
   from HB3VAR03 468 to 719, showing the structural boundary between the low-confidence upstream
   overhang (468-501) and the folded CIDRalpha1.4 core (502-719).
2. 15-sample ensemble convergence across 3 seeds x 5 diffusion samples per complex (minimum ipTM,
   3/3 triad engagement count, median and worst-case Chain B CA pose RMSD after superposing each
   sample onto the 31-residue EB/EBS pocket 648-678).
3. Heavy-atom residue contact counts (< 4.5 A) separated cleanly into folded CIDRalpha1.4 domain
   contacts (Chain A 35-252, HB3VAR03 502-719) versus upstream N-terminal tail contacts
   (Chain A 1-34, HB3VAR03 468-501).

Outputs:
  - 06_metrics/callouts38_binding_modes.csv
  - 06_metrics/callouts38_binding_modes.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from struct_utils import (
    apply_transform,
    ca_rmsd_paired,
    extract_ca_and_plddt,
    extract_heavy_by_res,
    parse_cif_atoms,
    parse_pdb_atoms,
)

STATUS_ORDER = {
    "breadth_CIDRa1.4+>=3of5": 1,
    "topFC_CIDRa1.4": 2,
    "topFC_CIDRa1.1": 3,
}

NTERM_END_AF3 = 34  # Chain A 1..34 = HB3VAR03 468..501 (upstream tail + KYEPPGD linker)
CORE_START_AF3 = 35  # Chain A 35..252 = HB3VAR03 502..719 (folded CIDRalpha1.4 domain)


def percentile_sorted(s: list[float], q: float) -> float:
    if not s:
        return float("nan")
    if len(s) == 1:
        return s[0]
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return s[lo]
    return s[lo] + (pos - lo) * (s[hi] - s[lo])


def pearson_r(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy) if dx > 0 and dy > 0 else 0.0


def load_aligned_complex(
    design_id: str,
    pred_id: str,
    aligned_pdb_dir: Path,
    cif_dir: Path,
    vdl_ca: dict[int, tuple[float, float, float]],
    eb_pairs: list[tuple[int, int]],
) -> tuple[
    dict[int, float],
    dict[int, tuple[float, float, float]],
    dict[int, list[tuple[float, float, float]]],
    dict[int, list[tuple[float, float, float]]],
]:
    """Load Chain A CA pLDDT, Chain B CA coordinates, and Chain A/B heavy atoms in the 8VDL frame."""
    pdb_path = aligned_pdb_dir / f"{design_id}_aligned8vdl.pdb"
    if pdb_path.exists():
        atoms = parse_pdb_atoms(pdb_path, chains={"A", "B"})
        _, plddt_a = extract_ca_and_plddt(atoms, "A")
        ca_b, _ = extract_ca_and_plddt(atoms, "B")
        hv_a = extract_heavy_by_res(atoms, "A")
        hv_b = extract_heavy_by_res(atoms, "B")
        return plddt_a, ca_b, hv_a, hv_b

    cif_path = cif_dir / f"{pred_id}_model.cif"
    if not cif_path.exists():
        alt = cif_dir / pred_id / f"{pred_id}_model.cif"
        if alt.exists():
            cif_path = alt
        else:
            raise SystemExit(f"Neither aligned PDB ({pdb_path}) nor CIF ({cif_path}) found for {design_id}")

    atoms = parse_cif_atoms(cif_path, chains={"A", "B"})
    ca_a_raw, plddt_a = extract_ca_and_plddt(atoms, "A")
    ca_b_raw, _ = extract_ca_and_plddt(atoms, "B")
    hv_a_raw = extract_heavy_by_res(atoms, "A")
    hv_b_raw = extract_heavy_by_res(atoms, "B")
    r_eb, t_eb, _, _ = ca_rmsd_paired(ca_a_raw, vdl_ca, eb_pairs)

    ca_b = {r: apply_transform([pt], r_eb, t_eb)[0] for r, pt in ca_b_raw.items()}
    hv_a = {r: apply_transform(pts, r_eb, t_eb) for r, pts in hv_a_raw.items()}
    hv_b = {r: apply_transform(pts, r_eb, t_eb) for r, pts in hv_b_raw.items()}
    return plddt_a, ca_b, hv_a, hv_b


def classify_convergence(
    triad: int,
    iptm: float,
    iptm_min: float,
    hpae: float,
    med_rmsd: float,
    max_rmsd: float,
) -> tuple[bool, str]:
    """Return (is_converged, plain_status_label)."""
    is_strict = (
        triad == 3
        and iptm >= 0.83
        and hpae <= 2.65
        and iptm_min >= 0.75
        and max_rmsd <= 2.0
    )
    if is_strict:
        return True, "Converged"
    if triad < 3 and max_rmsd > 3.0:
        if triad == 1:
            return False, "Rim-shifted (1/3 triad)"
        return False, f"Partial ({triad}/3, multi-pose)"
    if med_rmsd > 2.5 or iptm < 0.65 or hpae > 10.0:
        return False, "Unconverged (low ipTM)"
    if max_rmsd > 2.0 and iptm_min < 0.75:
        return False, "Multi-pose seed split"
    if max_rmsd > 2.0:
        return False, "1 outlier seed"
    return False, "Moderate ipTM (0.75)"


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent
    repo_dir = pfemp1_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary_csv", type=Path, default=base_dir / "06_metrics" / "callouts38_af3_summary.csv")
    ap.add_argument("--samples_csv", type=Path, default=base_dir / "06_metrics" / "callouts38_af3_all_samples.csv")
    ap.add_argument("--aligned_pdb_dir", type=Path, default=repo_dir / "_inbox" / "callouts38_8vdl_vmd" / "aligned_pdbs")
    ap.add_argument("--cif_dir", type=Path, default=repo_dir / "_inbox" / "callouts38_8vdl_top_cifs")
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--residue_map", type=Path, default=base_dir / "inputs" / "residue_map.json")
    ap.add_argument("--target_fasta", type=Path, default=base_dir / "inputs" / "target_cidra1_4.fasta")
    ap.add_argument("--out_csv", type=Path, default=base_dir / "06_metrics" / "callouts38_binding_modes.csv")
    ap.add_argument("--out_json", type=Path, default=base_dir / "06_metrics" / "callouts38_binding_modes.json")
    ap.add_argument("--contact_cutoff", type=float, default=4.5)
    args = ap.parse_args()

    summary_rows = list(csv.DictReader(args.summary_csv.open(newline="")))
    if len(summary_rows) != 38:
        raise SystemExit(f"Expected 38 rows in {args.summary_csv}, found {len(summary_rows)}")

    samples_by_id: dict[str, list[dict[str, str]]] = defaultdict(list)
    if args.samples_csv.exists():
        for srow in csv.DictReader(args.samples_csv.open(newline="")):
            samples_by_id[srow["design_id"]].append(srow)

    res_map = json.loads(args.residue_map.read_text())
    vdl_atoms = parse_pdb_atoms(args.crystal_pdb, chains={"C"})
    vdl_ca, _ = extract_ca_and_plddt(vdl_atoms, "C")
    eb_pairs = list(zip(res_map["eb_ebs_motif"]["af3_resnums"], res_map["eb_ebs_motif"]["vdl_resnums"]))

    fasta_lines = [ln.strip() for ln in args.target_fasta.read_text().splitlines() if ln.strip() and not ln.startswith(">")]
    antigen_seq = "".join(fasta_lines)
    n_ant = len(antigen_seq)
    if n_ant != 252:
        raise SystemExit(f"Expected 252-aa target sequence, got {n_ant}")

    c2 = args.contact_cutoff ** 2
    plddt_by_res: dict[int, list[float]] = defaultdict(list)
    contact_freq_by_res: dict[int, int] = defaultdict(int)
    records: list[dict[str, str | int | float]] = []

    for af3_rk, row in enumerate(summary_rows, start=1):
        did = row["design_id"]
        pred_id = row["pred_id"]
        plddt_a, ca_b, hv_a, hv_b = load_aligned_complex(
            did, pred_id, args.aligned_pdb_dir, args.cif_dir, vdl_ca, eb_pairs
        )

        for r_idx in range(1, n_ant + 1):
            if r_idx in plddt_a:
                plddt_by_res[r_idx].append(plddt_a[r_idx])

        b_pts = [ca_b[k] for k in sorted(ca_b)]
        d13 = [math.dist(b_pts[k], b_pts[k + 3]) for k in range(len(b_pts) - 3)]
        hel_frac = sum(1 for d in d13 if 4.6 <= d <= 5.9) / len(d13)
        ext_frac = sum(1 for d in d13 if d >= 8.5) / len(d13)
        scaffold_fold = "alpha/beta" if ext_frac >= 0.30 else "all-alpha"

        all_hb = [pt for pts in hv_b.values() for pt in pts]
        nterm_contacts = 0
        core_contacts = 0
        for a_res in range(1, n_ant + 1):
            pts_a = hv_a.get(a_res, [])
            if not pts_a:
                continue
            min_d2 = min(
                (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
                for x1, y1, z1 in pts_a
                for x2, y2, z2 in all_hb
            )
            if min_d2 < c2:
                contact_freq_by_res[a_res] += 1
                if a_res <= NTERM_END_AF3:
                    nterm_contacts += 1
                else:
                    core_contacts += 1

        p_1_25 = [plddt_a[r] for r in range(1, 26) if r in plddt_a]
        p_1_34 = [plddt_a[r] for r in range(1, NTERM_END_AF3 + 1) if r in plddt_a]
        p_core = [plddt_a[r] for r in range(CORE_START_AF3, n_ant + 1) if r in plddt_a]

        samps = samples_by_id.get(did, [])
        if samps:
            n_tri3 = sum(1 for s in samps if int(s["triad_contacts"]) == 3)
            max_rmsd = max(float(s["pose_rmsd_to_top"]) for s in samps)
        else:
            n_tri3 = 15 if int(row["triad_contacts"]) == 3 else 0
            max_rmsd = float(row["pose_rmsd_to_top_median"])

        iptm = float(row["iptm"])
        iptm_min = float(row["iptm_min"])
        hpae = float(row["min_hotspot_pae"])
        triad = int(row["triad_contacts"])
        med_rmsd = float(row["pose_rmsd_to_top_median"])

        is_conv, conv_label = classify_convergence(triad, iptm, iptm_min, hpae, med_rmsd, max_rmsd)

        records.append(
            {
                "af3_rank": af3_rk,
                "design_id": did,
                "status": row["status"],
                "is_converged": 1 if is_conv else 0,
                "convergence_label": conv_label,
                "scaffold_fold": scaffold_fold,
                "helical_frac": f"{hel_frac:.3f}",
                "extended_frac": f"{ext_frac:.3f}",
                "iptm": row["iptm"],
                "iptm_min": row["iptm_min"],
                "mean_ipae": row["mean_ipae"],
                "min_hotspot_pae": row["min_hotspot_pae"],
                "triad_contacts": triad,
                "n_samples_triad3": n_tri3,
                "design_window_contacts": int(row["design_window_contacts"]),
                "c7_epitope_contacts": int(row["c7_epitope_contacts"]),
                "fab_c7_clash_atoms_2_5A": int(row["fab_c7_clash_atoms_2_5A"]),
                "core_contacts_45A": core_contacts,
                "nterm_contacts_45A": nterm_contacts,
                "nterm_1_25_plddt_mean": f"{(sum(p_1_25) / len(p_1_25)):.2f}",
                "nterm_1_34_plddt_mean": f"{(sum(p_1_34) / len(p_1_34)):.2f}",
                "core_35_252_plddt_mean": f"{(sum(p_core) / len(p_core)):.2f}",
                "eb_ebs_rmsd_A": row["chain_a_rmsd_eb31"],
                "pose_rmsd_to_top_median": row["pose_rmsd_to_top_median"],
                "pose_rmsd_to_top_max": f"{max_rmsd:.3f}",
            }
        )

    # Order panels by experimental PepSeq callout category, then convergence, triad count, and AF3 rank
    ordered = sorted(
        records,
        key=lambda r: (
            STATUS_ORDER.get(str(r["status"]), 9),
            -int(r["is_converged"]),
            -int(r["triad_contacts"]),
            -float(r["iptm"]),
            int(r["af3_rank"]),
        ),
    )
    for idx, item in enumerate(ordered, start=1):
        item["panel_order"] = idx

    csv_fields = list(ordered[0].keys())
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=csv_fields)
        writer.writeheader()
        writer.writerows(ordered)

    residue_profile = []
    for r_idx in range(1, n_ant + 1):
        vals = sorted(plddt_by_res[r_idx])
        residue_profile.append(
            {
                "af3_res": r_idx,
                "hb3_res": r_idx + 467,
                "aa": antigen_seq[r_idx - 1],
                "plddt_min": round(vals[0], 2),
                "plddt_q25": round(percentile_sorted(vals, 0.25), 2),
                "plddt_median": round(percentile_sorted(vals, 0.50), 2),
                "plddt_q75": round(percentile_sorted(vals, 0.75), 2),
                "plddt_max": round(vals[-1], 2),
                "n_binders_contacting": contact_freq_by_res[r_idx],
            }
        )

    nterm_cts = [float(r["nterm_contacts_45A"]) for r in ordered]
    nterm_pld = [float(r["nterm_1_25_plddt_mean"]) for r in ordered]
    r_tail = pearson_r(nterm_cts, nterm_pld)

    n_conv = sum(int(r["is_converged"]) for r in ordered)
    n_zero_tail = sum(1 for r in ordered if int(r["is_converged"]) == 1 and int(r["nterm_contacts_45A"]) == 0)

    payload = {
        "n_complexes": len(ordered),
        "n_converged": n_conv,
        "n_converged_zero_nterm_contacts": n_zero_tail,
        "nterm_boundary_af3": NTERM_END_AF3,
        "nterm_boundary_hb3": NTERM_END_AF3 + 467,
        "core_start_af3": CORE_START_AF3,
        "core_start_hb3": CORE_START_AF3 + 467,
        "r_nterm_contacts_vs_nterm_plddt": round(r_tail, 4),
        "n_all_alpha": sum(1 for r in ordered if r["scaffold_fold"] == "all-alpha"),
        "n_alpha_beta": sum(1 for r in ordered if r["scaffold_fold"] == "alpha/beta"),
        "residue_plddt_profile": residue_profile,
    }
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"Wrote {args.out_csv} and {args.out_json}")
    print(f"  Converged single-pose 3/3 triad complexes: {n_conv}/{len(ordered)} ({n_zero_tail} with 0 N-term tail contacts)")
    print(f"  Pearson r(N-term contacts 468-501, N-term mean pLDDT 468-492) = {r_tail:+.3f}")


if __name__ == "__main__":
    main()
