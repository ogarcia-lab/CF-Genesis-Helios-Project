#!/usr/bin/env python3
"""Structural binding-mode characterization of the 38 8VDL-aligned AF3 callout complexes.

Because the 38 de novo minibinders have independent 103-residue sequences and chain topologies
(34 all-alpha helical bundles and 4 alpha/beta mixed scaffolds), naive sequence-indexed CA-RMSD
conflates internal chain wiring with 3D pocket placement. After superposing every complex onto
crystal 8VDL Chain C over the 31 resolved CA atoms of the EB/EBS motif (648-678), this script
characterizes binding geometry in the shared 8VDL coordinate frame using two topology-invariant
matrix decompositions plus 15-sample ensemble convergence:

1. Continuous antigen contact-footprint PCA:
   Builds the 38 x 252 smooth switching matrix S_{i,a} = 1 / (1 + (d_min(B_i, a) / 5.0 A)^4)
   over all 252 CIDRalpha1.4 residues (HB3VAR03 468-719), mean-centers across designs, and
   diagonalizes the dual Gram matrix G_S = (1/N) S_c S_c^T via exact Jacobi rotations to extract
   principal binding-footprint coordinates and antigen residue loadings.

2. Topology-independent 3D spatial backbone MDS:
   Computes the symmetric 38 x 38 nearest-neighbor (Chamfer) CA root-mean-square distance matrix
   D_{ij} between Chain B backbones in the fixed 8VDL coordinate frame, double-centers D^{(2)},
   and diagonalizes B = -1/2 J D^{(2)} J via Jacobi rotations to obtain metric 3D pose coordinates
   (MDS1, MDS2, MDS3) in Angstroms.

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


def jacobi_eigh(mat: list[list[float]], max_sweeps: int = 120, tol: float = 1e-12) -> tuple[list[float], list[list[float]]]:
    """Exact symmetric matrix eigendecomposition via cyclic/max-pivot Jacobi rotations.

    Returns (eigenvalues_desc, eigenvectors_cols) where eigenvectors_cols[i][k] is component i of eigenvector k.
    """
    m = len(mat)
    a = [row[:] for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(m)] for i in range(m)]

    for _ in range(max_sweeps * m):
        mx = 0.0
        p, q = 0, 1
        for i in range(m):
            row_i = a[i]
            for j in range(i + 1, m):
                val = abs(row_i[j])
                if val > mx:
                    mx = val
                    p, q = i, j
        if mx < tol:
            break

        apq = a[p][q]
        if abs(apq) < 1e-15:
            a[p][q] = a[q][p] = 0.0
            continue

        diff = a[q][q] - a[p][p]
        phi = diff / (2.0 * apq)
        t = (1.0 if phi >= 0.0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        tau = s / (1.0 + c)

        h = t * apq
        a[p][p] -= h
        a[q][q] += h
        a[p][q] = a[q][p] = 0.0

        for i in range(m):
            if i != p and i != q:
                ip1, ip2 = (i, p) if i < p else (p, i)
                iq1, iq2 = (i, q) if i < q else (q, i)
                g = a[ip1][ip2]
                hh = a[iq1][iq2]
                new_p = g - s * (hh + g * tau)
                new_q = hh + s * (g - hh * tau)
                a[i][p] = a[p][i] = new_p
                a[i][q] = a[q][i] = new_q
            vip = v[i][p]
            viq = v[i][q]
            v[i][p] = vip - s * (viq + vip * tau)
            v[i][q] = viq + s * (vip - viq * tau)

    order = sorted(range(m), key=lambda k: -a[k][k])
    evals = [a[k][k] for k in order]
    evecs = [[v[i][k] for k in order] for i in range(m)]
    return evals, evecs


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
) -> tuple[dict[int, tuple[float, float, float]], dict[int, tuple[float, float, float]], dict[int, list[tuple[float, float, float]]], dict[int, list[tuple[float, float, float]]]]:
    """Load Chain A/B CA and heavy atoms in the shared 8VDL Chain C coordinate frame."""
    pdb_path = aligned_pdb_dir / f"{design_id}_aligned8vdl.pdb"
    if pdb_path.exists():
        atoms = parse_pdb_atoms(pdb_path, chains={"A", "B"})
        ca_a, _ = extract_ca_and_plddt(atoms, "A")
        ca_b, _ = extract_ca_and_plddt(atoms, "B")
        hv_a = extract_heavy_by_res(atoms, "A")
        hv_b = extract_heavy_by_res(atoms, "B")
        return ca_a, ca_b, hv_a, hv_b

    cif_path = cif_dir / f"{pred_id}_model.cif"
    if not cif_path.exists():
        alt = cif_dir / pred_id / f"{pred_id}_model.cif"
        if alt.exists():
            cif_path = alt
        else:
            raise SystemExit(f"Neither aligned PDB ({pdb_path}) nor CIF ({cif_path}) found for {design_id}")

    atoms = parse_cif_atoms(cif_path, chains={"A", "B"})
    ca_a_raw, _ = extract_ca_and_plddt(atoms, "A")
    ca_b_raw, _ = extract_ca_and_plddt(atoms, "B")
    hv_a_raw = extract_heavy_by_res(atoms, "A")
    hv_b_raw = extract_heavy_by_res(atoms, "B")
    r_eb, t_eb, _, _ = ca_rmsd_paired(ca_a_raw, vdl_ca, eb_pairs)

    ca_a = {r: apply_transform([pt], r_eb, t_eb)[0] for r, pt in ca_a_raw.items()}
    ca_b = {r: apply_transform([pt], r_eb, t_eb)[0] for r, pt in ca_b_raw.items()}
    hv_a = {r: apply_transform(pts, r_eb, t_eb) for r, pts in hv_a_raw.items()}
    hv_b = {r: apply_transform(pts, r_eb, t_eb) for r, pts in hv_b_raw.items()}
    return ca_a, ca_b, hv_a, hv_b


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
    ap.add_argument("--switch_d0", type=float, default=5.0)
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

    b_ca_lists: list[list[tuple[float, float, float]]] = []
    contact_mat: list[list[float]] = []
    fold_records: list[dict[str, float | str | int]] = []

    d0_4 = args.switch_d0 ** 4
    for af3_rk, row in enumerate(summary_rows, start=1):
        did = row["design_id"]
        pred_id = row["pred_id"]
        _, ca_b, hv_a, hv_b = load_aligned_complex(did, pred_id, args.aligned_pdb_dir, args.cif_dir, vdl_ca, eb_pairs)
        b_pts = [ca_b[k] for k in sorted(ca_b)]
        b_ca_lists.append(b_pts)

        all_hb = [pt for pts in hv_b.values() for pt in pts]
        sw_vec: list[float] = []
        for a_res in range(1, n_ant + 1):
            pts_a = hv_a.get(a_res, [])
            min_d2 = min(
                (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
                for x1, y1, z1 in pts_a
                for x2, y2, z2 in all_hb
            )
            sw_vec.append(1.0 / (1.0 + (min_d2 * min_d2) / d0_4))
        contact_mat.append(sw_vec)

        d13 = [math.dist(b_pts[k], b_pts[k + 3]) for k in range(len(b_pts) - 3)]
        hel_frac = sum(1 for d in d13 if 4.6 <= d <= 5.9) / len(d13)
        ext_frac = sum(1 for d in d13 if d >= 8.5) / len(d13)
        scaffold_fold = "alpha/beta" if ext_frac >= 0.30 else "all-alpha"

        samps = samples_by_id.get(did, [])
        if samps:
            n_tri3 = sum(1 for s in samps if int(s["triad_contacts"]) == 3)
            max_rmsd = max(float(s["pose_rmsd_to_top"]) for s in samps)
        else:
            n_tri3 = 15 if int(row["triad_contacts"]) == 3 else 0
            max_rmsd = float(row["pose_rmsd_to_top_median"])

        flap_coord = sum(sw_vec[0:26])       # Chain A 1-26 (HB3VAR03 468-493 N-term beta-hairpin flap)
        cleft_coord = sum(sw_vec[180:211])   # Chain A 181-211 (HB3VAR03 648-678 EB/EBS motif)
        core_coord = sum(sw_vec[44:55]) + sum(sw_vec[107:120])

        fold_records.append(
            {
                "af3_rank": af3_rk,
                "helical_frac": hel_frac,
                "extended_frac": ext_frac,
                "scaffold_fold": scaffold_fold,
                "n_samples_triad3": n_tri3,
                "max_pose_rmsd": max_rmsd,
                "flap_coord": flap_coord,
                "cleft_coord": cleft_coord,
                "core_coord": core_coord,
            }
        )

    n = len(summary_rows)

    # 1. Exact PCA on continuous antigen contact-footprint matrix S (38 x 252)
    mean_s = [sum(contact_mat[i][a] for i in range(n)) / n for a in range(n_ant)]
    sc = [[contact_mat[i][a] - mean_s[a] for a in range(n_ant)] for i in range(n)]
    gram_s = [[sum(sc[i][a] * sc[j][a] for a in range(n_ant)) / n for j in range(n)] for i in range(n)]
    evals_s, evecs_s = jacobi_eigh(gram_s)
    tot_var_s = sum(e for e in evals_s if e > 0.0)

    # Orient PC1 so positive PC1 = groove-centered / flap-independent (negatively correlated with flap_coord)
    raw_pc1 = [evecs_s[i][0] * math.sqrt(max(0.0, evals_s[0])) for i in range(n)]
    flaps = [float(rec["flap_coord"]) for rec in fold_records]
    sign_pc1 = -1.0 if pearson_r(raw_pc1, flaps) > 0.0 else 1.0

    # Orient PC2 so alpha/beta scaffolds lie on positive PC2
    raw_pc2 = [evecs_s[i][1] * math.sqrt(max(0.0, evals_s[1])) for i in range(n)]
    exts = [float(rec["extended_frac"]) for rec in fold_records]
    sign_pc2 = 1.0 if pearson_r(raw_pc2, exts) >= 0.0 else -1.0

    pc1_scores = [sign_pc1 * v for v in raw_pc1]
    pc2_scores = [sign_pc2 * v for v in raw_pc2]
    pc3_scores = [evecs_s[i][2] * math.sqrt(max(0.0, evals_s[2])) for i in range(n)]

    loadings_pc1 = [
        sign_pc1 * sum(sc[i][a] * evecs_s[i][0] for i in range(n)) / math.sqrt(n * evals_s[0])
        for a in range(n_ant)
    ]

    # 2. Symmetric 38 x 38 3D spatial Chamfer CA-RMSD matrix D in fixed 8VDL coordinate frame
    dist_mat = [[0.0] * n for _ in range(n)]
    for i in range(n):
        bi = b_ca_lists[i]
        len_bi = len(bi)
        for j in range(i + 1, n):
            bj = b_ca_lists[j]
            len_bj = len(bj)
            s_ij = sum(min((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 for x2, y2, z2 in bj) for x1, y1, z1 in bi) / len_bi
            s_ji = sum(min((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 for x2, y2, z2 in bi) for x1, y1, z1 in bj) / len_bj
            d_val = math.sqrt(0.5 * (s_ij + s_ji))
            dist_mat[i][j] = dist_mat[j][i] = d_val

    d2 = [[dist_mat[i][j] ** 2 for j in range(n)] for i in range(n)]
    row_means = [sum(d2[i]) / n for i in range(n)]
    grand_mean = sum(row_means) / n
    gram_d = [[-0.5 * (d2[i][j] - row_means[i] - row_means[j] + grand_mean) for j in range(n)] for i in range(n)]
    evals_d, evecs_d = jacobi_eigh(gram_d)
    pos_var_d = sum(e for e in evals_d if e > 0.0)

    raw_mds1 = [evecs_d[i][0] * math.sqrt(max(0.0, evals_d[0])) for i in range(n)]
    raw_mds2 = [evecs_d[i][1] * math.sqrt(max(0.0, evals_d[1])) for i in range(n)]
    sign_mds1 = 1.0 if pearson_r(raw_mds1, pc1_scores) >= 0.0 else -1.0
    sign_mds2 = 1.0 if pearson_r(raw_mds2, exts) >= 0.0 else -1.0

    mds1_scores = [sign_mds1 * v for v in raw_mds1]
    mds2_scores = [sign_mds2 * v for v in raw_mds2]
    mds3_scores = [evecs_d[i][2] * math.sqrt(max(0.0, evals_d[2])) for i in range(n)]

    # 3. Assign outcome tier & structural binding mode
    #    - Mode I-A: Converged triad (3/3, ipTM >= 0.83, hPAE <= 2.65, min_ipTM >= 0.75, max_rmsd <= 2.0) + flap-bridging (PC1 < 0)
    #    - Mode I-B: Converged triad (same strict convergence criteria) + groove-centered / flap-independent (PC1 >= 0)
    #    - Group II: Partial triad (2/3), moderate ipTM (0.70-0.82), elevated hPAE (2.65-5.0 A), or multi-modal seed split (min_ipTM < 0.75 with med_rmsd <= 2.0)
    #    - Group III: Unconverged / low-confidence or rim-shifted models (med_rmsd > 2.5 A or hPAE > 10 A or triad <= 1)
    MODE_ORDER = {
        "Mode I-A": 1,
        "Mode I-B": 2,
        "Group II": 3,
        "Group III": 4,
    }
    MODE_DESC = {
        "Mode I-A": "Converged triad, flap-bridging",
        "Mode I-B": "Converged triad, groove-centered",
        "Group II": "Partial, moderate, or multi-modal",
        "Group III": "Unconverged or rim-shifted",
    }

    enriched: list[dict[str, str | int | float]] = []
    for i, row in enumerate(summary_rows):
        rec = fold_records[i]
        iptm = float(row["iptm"])
        iptm_min = float(row["iptm_min"])
        hpae = float(row["min_hotspot_pae"])
        triad = int(row["triad_contacts"])
        med_rmsd = float(row["pose_rmsd_to_top_median"])
        max_rmsd = float(rec["max_pose_rmsd"])
        pc1 = pc1_scores[i]

        is_unconverged = med_rmsd > 2.5 or hpae > 10.0 or triad <= 1 or iptm < 0.65
        is_strict_converged = (
            not is_unconverged
            and triad == 3
            and iptm >= 0.83
            and hpae <= 2.65
            and iptm_min >= 0.75
            and max_rmsd <= 2.0
        )

        if is_unconverged:
            mode_id = "Group III"
        elif is_strict_converged:
            mode_id = "Mode I-A" if pc1 < 0.0 else "Mode I-B"
        else:
            mode_id = "Group II"

        enriched.append(
            {
                "orig_idx": i,
                "af3_rank": int(rec["af3_rank"]),
                "design_id": row["design_id"],
                "status": row["status"],
                "structural_group": mode_id,
                "structural_group_desc": MODE_DESC[mode_id],
                "scaffold_fold": str(rec["scaffold_fold"]),
                "helical_frac": f"{float(rec['helical_frac']):.3f}",
                "extended_frac": f"{float(rec['extended_frac']):.3f}",
                "iptm": row["iptm"],
                "iptm_min": row["iptm_min"],
                "mean_ipae": row["mean_ipae"],
                "min_hotspot_pae": row["min_hotspot_pae"],
                "triad_contacts": triad,
                "n_samples_triad3": int(rec["n_samples_triad3"]),
                "design_window_contacts": int(row["design_window_contacts"]),
                "c7_epitope_contacts": int(row["c7_epitope_contacts"]),
                "fab_c7_clash_atoms_2_5A": int(row["fab_c7_clash_atoms_2_5A"]),
                "pose_rmsd_to_top_median": row["pose_rmsd_to_top_median"],
                "pose_rmsd_to_top_max": f"{max_rmsd:.3f}",
                "flap_coord_468_493": f"{float(rec['flap_coord']):.2f}",
                "cleft_coord_648_678": f"{float(rec['cleft_coord']):.2f}",
                "contact_pc1": f"{pc1:.4f}",
                "contact_pc2": f"{pc2_scores[i]:.4f}",
                "contact_pc3": f"{pc3_scores[i]:.4f}",
                "mds1_A": f"{mds1_scores[i]:.3f}",
                "mds2_A": f"{mds2_scores[i]:.3f}",
                "mds3_A": f"{mds3_scores[i]:.3f}",
            }
        )

    # Sort within Mode I-A and Mode I-B by AF3 rank (or MDS1 for seriated heatmap)
    panel_ordered = sorted(
        enriched,
        key=lambda r: (MODE_ORDER[str(r["structural_group"])], int(r["af3_rank"])),
    )
    for p_idx, item in enumerate(panel_ordered, start=1):
        item["panel_order"] = p_idx

    # Seriation order for 38x38 heatmap: group by structural_group, then continuous MDS1 coordinate within each group
    heatmap_ordered = sorted(
        enriched,
        key=lambda r: (MODE_ORDER[str(r["structural_group"])], float(r["mds1_A"])),
    )
    seriated_indices = [int(r["orig_idx"]) for r in heatmap_ordered]
    seriated_matrix = [
        [round(dist_mat[i][j], 3) for j in seriated_indices]
        for i in seriated_indices
    ]

    # Top antigen residue loadings on PC1
    pos_res = sorted(range(n_ant), key=lambda a: -loadings_pc1[a])[:8]
    neg_res = sorted(range(n_ant), key=lambda a: loadings_pc1[a])[:8]

    csv_fields = [k for k in panel_ordered[0].keys() if k != "orig_idx"]
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=csv_fields)
        writer.writeheader()
        for item in panel_ordered:
            writer.writerow({k: item[k] for k in csv_fields})

    counts_by_group: dict[str, int] = defaultdict(int)
    for item in panel_ordered:
        counts_by_group[str(item["structural_group"])] += 1

    summary_payload = {
        "n_complexes": n,
        "contact_pca_var_pct": [round(100.0 * e / tot_var_s, 2) for e in evals_s[:6]],
        "spatial_mds_var_pct": [round(100.0 * e / pos_var_d, 2) for e in evals_d[:6]],
        "r_mds1_vs_contact_pc1": round(pearson_r(mds1_scores, pc1_scores), 4),
        "r_contact_pc1_vs_flap_coord": round(pearson_r(pc1_scores, flaps), 4),
        "group_counts": dict(counts_by_group),
        "n_all_alpha": sum(1 for item in panel_ordered if item["scaffold_fold"] == "all-alpha"),
        "n_alpha_beta": sum(1 for item in panel_ordered if item["scaffold_fold"] == "alpha/beta"),
        "pc1_positive_groove_residues": [
            {"af3_res": a + 1, "hb3_res": a + 468, "aa": antigen_seq[a], "loading": round(loadings_pc1[a], 4)}
            for a in pos_res
        ],
        "pc1_negative_flap_residues": [
            {"af3_res": a + 1, "hb3_res": a + 468, "aa": antigen_seq[a], "loading": round(loadings_pc1[a], 4)}
            for a in neg_res
        ],
        "heatmap_order": [
            {
                "design_id": r["design_id"],
                "af3_rank": r["af3_rank"],
                "structural_group": r["structural_group"],
                "status": r["status"],
                "scaffold_fold": r["scaffold_fold"],
                "mds1_A": float(r["mds1_A"]),
            }
            for r in heatmap_ordered
        ],
        "seriated_chamfer_rmsd_A": seriated_matrix,
    }
    args.out_json.write_text(json.dumps(summary_payload, indent=2) + "\n")

    print(f"Wrote {args.out_csv} and {args.out_json}")
    print(f"  Contact-footprint PCA top 3 variance (%): {summary_payload['contact_pca_var_pct'][:3]}")
    print(f"  3D spatial Chamfer-MDS top 3 variance (%): {summary_payload['spatial_mds_var_pct'][:3]}")
    print(f"  Pearson r(MDS1, Contact PC1) = {summary_payload['r_mds1_vs_contact_pc1']:+.3f}")
    print(f"  Pearson r(Contact PC1, N-term flap 468-493 coord) = {summary_payload['r_contact_pc1_vs_flap_coord']:+.3f}")
    print(f"  Group counts: {dict(counts_by_group)} | Folds: {summary_payload['n_all_alpha']} all-alpha, {summary_payload['n_alpha_beta']} alpha/beta")


if __name__ == "__main__":
    main()
