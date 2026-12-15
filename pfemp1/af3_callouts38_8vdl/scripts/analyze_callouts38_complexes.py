#!/usr/bin/env python3
"""Analyze AF3 complex predictions for the 38 callouts against HB3VAR03 CIDRalpha1.4 (8VDL)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from struct_utils import (
    SpatialGrid,
    apply_transform,
    ca_rmsd_paired,
    direct_rmsd,
    extract_ca_and_plddt,
    extract_heavy_by_res,
    mean,
    median,
    min_heavy_dist,
    parse_cif_atoms,
    parse_pdb_atoms,
    parse_pdb_text,
    stdev,
)

CLASS_ORDER = {
    "c7_competitive": 0,
    "c7_adjacent": 1,
    "off_target_backside": 2,
    "missing": 3,
}

STATUS_ORDER = [
    "breadth_CIDRa1.4+>=3of5",
    "topFC_CIDRa1.4",
    "topFC_CIDRa1.1",
]

_ID_CLEAN = re.compile(r"[^a-z0-9]+")
_SAMPLE_RE = re.compile(r"seed-(\d+)_sample-(\d+)")


def sanitize_id(raw: str) -> str:
    return _ID_CLEAN.sub("-", raw.strip().lower()).strip("-")


def fmt(val: float | int | str | None, digits: int = 3) -> str:
    if val is None or val == "NA":
        return "NA"
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        if val != val:
            return "NA"
        return f"{val:.{digits}f}"
    return str(val)


def load_reference_binders(zip_path: Path | None, lx_pdb_dir: Path | None) -> tuple[dict[str, dict[int, tuple[float, float, float]]], str]:
    """Load reference binder CA coordinates keyed by design_id."""
    refs: dict[str, dict[int, tuple[float, float, float]]] = {}
    if lx_pdb_dir is not None and lx_pdb_dir.exists():
        for p in sorted(lx_pdb_dir.glob("*.pdb")):
            atoms = parse_pdb_atoms(p)
            ch = "B" if "B" in atoms else ("A" if "A" in atoms else next(iter(atoms), ""))
            if ch:
                ca, _ = extract_ca_and_plddt(atoms, ch)
                refs[p.stem] = ca
        return refs, f"lx_pdb_dir:{lx_pdb_dir}"

    if zip_path is not None and zip_path.exists():
        with zipfile.ZipFile(zip_path) as zf:
            for name in zf.namelist():
                if name.endswith(".pdb") and "/structures/" in name:
                    design_id = Path(name).stem
                    atoms = parse_pdb_text(zf.read(name).decode("utf-8"))
                    ch = "A" if "A" in atoms else next(iter(atoms), "")
                    if ch:
                        ca, _ = extract_ca_and_plddt(atoms, ch)
                        refs[design_id] = ca
        return refs, "prior_oct8_monomer_pdb"

    return refs, "none"


def classify_pose(triad_contacts: int, dw_contacts: int, clash_25: int, overlap_40: int) -> str:
    if triad_contacts >= 1 and clash_25 >= 5:
        return "c7_competitive"
    if dw_contacts >= 1 or overlap_40 >= 5:
        return "c7_adjacent"
    return "off_target_backside"


def compute_pae_metrics(
    conf: dict,
    a_heavy: dict[int, list[tuple[float, float, float]]],
    b_heavy: dict[int, list[tuple[float, float, float]]],
    triad_af3: list[int],
    contact_pae_cutoff: float = 8.0,
) -> tuple[float, float, float]:
    """Return (mean_ipae, contact_ipae, min_hotspot_pae) from AF3 confidences JSON."""
    t_chains = conf.get("token_chain_ids") or []
    t_res = conf.get("token_res_ids") or []
    pae = conf.get("pae") or []
    if not t_chains or not t_res or not pae:
        return float("nan"), float("nan"), float("nan")

    a_tokens: dict[int, int] = {}
    b_tokens: dict[int, int] = {}
    for idx, (ch, rid) in enumerate(zip(t_chains, t_res)):
        if ch == "A" and rid not in a_tokens:
            a_tokens[rid] = idx
        elif ch == "B" and rid not in b_tokens:
            b_tokens[rid] = idx

    a_idx_list = list(a_tokens.values())
    b_idx_list = list(b_tokens.values())
    if not a_idx_list or not b_idx_list:
        return float("nan"), float("nan"), float("nan")

    # Mean across all A->B and B->A cross-chain entries
    cross_sum = 0.0
    cross_n = 0
    for ia in a_idx_list:
        row_a = pae[ia]
        for ib in b_idx_list:
            cross_sum += row_a[ib] + pae[ib][ia]
            cross_n += 2
    mean_ipae = cross_sum / cross_n if cross_n else float("nan")

    # Min symmetrized PAE between any Chain B residue and core triad A residues
    min_hot = math.inf
    for a_r in triad_af3:
        ia = a_tokens.get(a_r)
        if ia is None:
            continue
        for ib in b_idx_list:
            sym_val = 0.5 * (pae[ia][ib] + pae[ib][ia])
            if sym_val < min_hot:
                min_hot = sym_val
    min_hotspot_pae = min_hot if min_hot < math.inf else float("nan")

    # Mean symmetrized PAE over heavy-atom residue contacts (< 8.0 A) using bounding-box prefilter
    b_bounds: list[tuple[int, int, float, float, float, float, float, float, list[tuple[float, float, float]]]] = []
    for b_r, pts_b in b_heavy.items():
        ib = b_tokens.get(b_r)
        if ib is None or not pts_b:
            continue
        xs = [p[0] for p in pts_b]
        ys = [p[1] for p in pts_b]
        zs = [p[2] for p in pts_b]
        b_bounds.append((b_r, ib, min(xs), max(xs), min(ys), max(ys), min(zs), max(zs), pts_b))

    c2 = contact_pae_cutoff * contact_pae_cutoff
    contact_vals: list[float] = []
    for a_r, pts_a in a_heavy.items():
        ia = a_tokens.get(a_r)
        if ia is None or not pts_a:
            continue
        axs = [p[0] for p in pts_a]
        ays = [p[1] for p in pts_a]
        azs = [p[2] for p in pts_a]
        ax0, ax1 = min(axs) - contact_pae_cutoff, max(axs) + contact_pae_cutoff
        ay0, ay1 = min(ays) - contact_pae_cutoff, max(ays) + contact_pae_cutoff
        az0, az1 = min(azs) - contact_pae_cutoff, max(azs) + contact_pae_cutoff
        for _br, ib, bx0, bx1, by0, by1, bz0, bz1, pts_b in b_bounds:
            if bx1 < ax0 or bx0 > ax1 or by1 < ay0 or by0 > ay1 or bz1 < az0 or bz0 > az1:
                continue
            close = False
            for x1, y1, z1 in pts_a:
                for x2, y2, z2 in pts_b:
                    if (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 < c2:
                        close = True
                        break
                if close:
                    break
            if close:
                contact_vals.append(0.5 * (pae[ia][ib] + pae[ib][ia]))

    contact_ipae = mean(contact_vals) if contact_vals else float("nan")
    return mean_ipae, contact_ipae, min_hotspot_pae


def evaluate_model(
    cif_path: Path,
    conf_path: Path,
    sum_path: Path,
    res_map: dict,
    vdl_ca: dict[int, tuple[float, float, float]],
    fab_grid: SpatialGrid,
    ref_binder_ca: dict[int, tuple[float, float, float]] | None,
    contact_cutoff: float,
    top_chain_a_ca: dict[int, tuple[float, float, float]] | None = None,
    top_chain_b_ca: dict[int, tuple[float, float, float]] | None = None,
) -> tuple[dict, dict[int, tuple[float, float, float]], dict[int, tuple[float, float, float]]]:
    """Evaluate a single AF3 complex model CIF + confidences."""
    atoms = parse_cif_atoms(cif_path, chains={"A", "B"})
    ca_a, plddt_a = extract_ca_and_plddt(atoms, "A")
    ca_b, plddt_b = extract_ca_and_plddt(atoms, "B")
    heavy_a = extract_heavy_by_res(atoms, "A")
    heavy_b = extract_heavy_by_res(atoms, "B")

    conf = json.loads(conf_path.read_text()) if conf_path.exists() else {}
    sc = json.loads(sum_path.read_text()) if sum_path.exists() else {}

    eb_af3 = res_map["eb_ebs_motif"]["af3_resnums"]
    eb_vdl = res_map["eb_ebs_motif"]["vdl_resnums"]
    dw_af3 = res_map["design_window"]["af3_resnums"]
    dw_vdl = res_map["design_window"]["vdl_resnums"]
    c7_af3 = res_map["c7_epitope"]["af3_resnums"]
    triad_info = res_map["core_triad"]
    triad_af3 = [triad_info[k]["af3_pos"] for k in ("655", "656", "666")]

    plddt_a_vals = [plddt_a[r] for r in sorted(plddt_a)]
    eb_plddt_vals = [plddt_a[r] for r in eb_af3 if r in plddt_a]
    plddt_b_vals = [plddt_b[r] for r in sorted(plddt_b)]

    all_pairs = [(af3_r, int(vdl_r)) for vdl_r, af3_r in res_map["resolved_vdl_to_af3"].items()]
    eb_pairs = list(zip(eb_af3, eb_vdl))
    dw_pairs = list(zip(dw_af3, dw_vdl))

    _, _, rmsd_a_76, _ = ca_rmsd_paired(ca_a, vdl_ca, all_pairs)
    r_eb, t_eb, rmsd_a_eb, _ = ca_rmsd_paired(ca_a, vdl_ca, eb_pairs)
    _, _, rmsd_a_dw, _ = ca_rmsd_paired(ca_a, vdl_ca, dw_pairs)

    binder_rmsd = float("nan")
    if ref_binder_ca:
        b_pairs = [(r, r) for r in sorted(ca_b) if r in ref_binder_ca]
        if len(b_pairs) >= 3:
            _, _, binder_rmsd, _ = ca_rmsd_paired(ca_b, ref_binder_ca, b_pairs)

    # Interface confidence
    cp_iptm = sc.get("chain_pair_iptm")
    cp_pae_min = sc.get("chain_pair_pae_min")
    iptm_ab = cp_iptm[0][1] if isinstance(cp_iptm, list) and len(cp_iptm) >= 2 else float("nan")
    pae_min_ab = cp_pae_min[0][1] if isinstance(cp_pae_min, list) and len(cp_pae_min) >= 2 else float("nan")

    mean_ipae, contact_ipae, min_hotspot_pae = compute_pae_metrics(conf, heavy_a, heavy_b, triad_af3)

    # Hotspot & epitope heavy-atom distances
    all_b_pts = [pt for pts in heavy_b.values() for pt in pts]
    d_triad = [min_heavy_dist(heavy_a.get(pos, []), all_b_pts) for pos in triad_af3]
    triad_labels = [lbl for lbl, d in zip(["F655", "F656", "E666"], d_triad) if d < contact_cutoff]

    dw_dists = [min_heavy_dist(heavy_a.get(pos, []), all_b_pts) for pos in dw_af3]
    dw_contacts = sum(1 for d in dw_dists if d < contact_cutoff)

    c7_dists = [min_heavy_dist(heavy_a.get(pos, []), all_b_pts) for pos in c7_af3]
    c7_contacts = sum(1 for d in c7_dists if d < contact_cutoff)

    # Competitive binding check vs crystal Fab C7 in 8VDL frame (superposed on EB/EBS 648-678)
    clash_25 = 0
    overlap_40 = 0
    clash_res = 0
    min_fab_dist = math.inf
    for b_r, pts_b in heavy_b.items():
        pts_tx = apply_transform(pts_b, r_eb, t_eb)
        res_clashed = False
        for pt in pts_tx:
            if fab_grid.has_within(pt, 2.5):
                clash_25 += 1
                res_clashed = True
            if fab_grid.has_within(pt, 4.0):
                overlap_40 += 1
            d_pt = fab_grid.min_dist_to_point(pt)
            if d_pt < min_fab_dist:
                min_fab_dist = d_pt
        if res_clashed:
            clash_res += 1

    b_class = classify_pose(len(triad_labels), dw_contacts, clash_25, overlap_40)

    # Pose RMSD to top model after superposing Chain A on EB/EBS 181-211
    pose_rmsd_to_top = float("nan")
    if top_chain_a_ca is not None and top_chain_b_ca is not None:
        top_eb_pairs = [(r, r) for r in eb_af3 if r in ca_a and r in top_chain_a_ca]
        common_b = [r for r in sorted(ca_b) if r in top_chain_b_ca]
        if len(top_eb_pairs) >= 3 and len(common_b) >= 3:
            r_top, t_top, _, _ = ca_rmsd_paired(ca_a, top_chain_a_ca, top_eb_pairs)
            tx_b = apply_transform([ca_b[r] for r in common_b], r_top, t_top)
            pose_rmsd_to_top = direct_rmsd(tx_b, [top_chain_b_ca[r] for r in common_b])

    metrics = {
        "chain_a_plddt_mean": mean(plddt_a_vals),
        "chain_a_plddt_median": median(plddt_a_vals),
        "chain_a_frac_plddt_ge70": (
            sum(1 for v in plddt_a_vals if v >= 70.0) / len(plddt_a_vals) if plddt_a_vals else float("nan")
        ),
        "eb_ebs_plddt_mean": mean(eb_plddt_vals),
        "eb_ebs_plddt_median": median(eb_plddt_vals),
        "chain_a_rmsd_all76": rmsd_a_76,
        "chain_a_rmsd_eb31": rmsd_a_eb,
        "chain_a_rmsd_dw20": rmsd_a_dw,
        "chain_b_plddt_mean": mean(plddt_b_vals),
        "chain_b_plddt_median": median(plddt_b_vals),
        "binder_rmsd_vs_ref": binder_rmsd,
        "iptm": sc.get("iptm", float("nan")),
        "ptm": sc.get("ptm", float("nan")),
        "ranking_score": sc.get("ranking_score", float("nan")),
        "chain_pair_iptm_AB": iptm_ab,
        "chain_pair_pae_min_AB": pae_min_ab,
        "has_clash": sc.get("has_clash", float("nan")),
        "fraction_disordered": sc.get("fraction_disordered", float("nan")),
        "mean_ipae": mean_ipae,
        "contact_ipae": contact_ipae,
        "min_hotspot_pae": min_hotspot_pae,
        "d_F655": d_triad[0],
        "d_F656": d_triad[1],
        "d_E666": d_triad[2],
        "triad_contacts": len(triad_labels),
        "triad_contact_labels": ";".join(triad_labels) if triad_labels else "none",
        "design_window_contacts": dw_contacts,
        "design_window_frac": dw_contacts / len(dw_af3),
        "min_dist_design_window": min(dw_dists) if dw_dists else float("nan"),
        "c7_epitope_contacts": c7_contacts,
        "c7_epitope_frac": c7_contacts / len(c7_af3),
        "fab_c7_clash_atoms_2_5A": clash_25,
        "fab_c7_overlap_atoms_4_0A": overlap_40,
        "fab_c7_clash_residues": clash_res,
        "min_dist_fab_c7": min_fab_dist if min_fab_dist < math.inf else float("nan"),
        "binding_site_class": b_class,
        "pose_rmsd_to_top": pose_rmsd_to_top,
    }
    return metrics, ca_a, ca_b


def discover_samples(pred_dir: Path, pred_id: str) -> tuple[tuple[Path, Path, Path] | None, list[tuple[str, str, Path, Path, Path]]]:
    """Return (top_files, [(seed, sample, cif, conf, sum_conf), ...])."""
    top_cif = pred_dir / f"{pred_id}_model.cif"
    if not top_cif.exists():
        cifs = sorted(pred_dir.glob("*_model.cif"))
        top_cif = cifs[0] if cifs else top_cif
    top_files = None
    if top_cif.exists():
        stem = top_cif.name[: -len("_model.cif")]
        top_files = (
            top_cif,
            pred_dir / f"{stem}_confidences.json",
            pred_dir / f"{stem}_summary_confidences.json",
        )

    samples = []
    for sub in sorted(pred_dir.iterdir()):
        if not sub.is_dir():
            continue
        m = _SAMPLE_RE.fullmatch(sub.name)
        if not m:
            continue
        mcif = sub / "model.cif"
        if not mcif.exists():
            continue
        samples.append((m.group(1), m.group(2), mcif, sub / "confidences.json", sub / "summary_confidences.json"))

    return top_files, samples


def write_markdown_report(
    report_path: Path,
    summary_rows: list[dict],
    ref_source: str,
    contact_cutoff: float,
    af3_out_dir: Path,
) -> None:
    present_rows = [r for r in summary_rows if r["af3_status"] == "ok"]
    missing_count = len(summary_rows) - len(present_rows)

    def _fvals(rows: list[dict], key: str) -> list[float]:
        out = []
        for r in rows:
            try:
                v = float(r[key])
                if v == v:
                    out.append(v)
            except (TypeError, ValueError):
                continue
        return out

    lines = [
        "# AlphaFold3 Complex Analysis for the 38 Callout Minibinders",
        "",
        f"Evaluated {len(present_rows)} of {len(summary_rows)} callout complexes from `{af3_out_dir}` "
        f"against HB3VAR03 CIDRalpha1.4 (252-aa `cidra1-4-hb3var03-hb3`, mapped at offset `-467` to crystal `8VDL` Chain C). "
        f"Heavy-atom contacts use a `{contact_cutoff:.1f}` A cutoff, and binder reference RMSD uses `{ref_source}`.",
        "",
    ]
    if missing_count:
        lines.append(
            f"Note: {missing_count} of {len(summary_rows)} callouts do not yet have predictions in `{af3_out_dir}` "
            "and are marked `missing` in the summary table."
        )
        lines.append("")

    # Group comparison table
    lines.extend(
        [
            "## Group Comparison Across Assay Callout Categories",
            "",
            "| Status group | n (ok/total) | Chain A med pLDDT | EB/EBS RMSD (A) | Chain B med pLDDT | Med ipTM | Med mean iPAE | Triad >=2/3 | C7 competitive | C7 adjacent | Off-target |",
            "|---|---|---|---|---|---|---|---|---|---|---|",
        ]
    )
    for st in STATUS_ORDER:
        all_g = [r for r in summary_rows if r["status"] == st]
        ok_g = [r for r in all_g if r["af3_status"] == "ok"]
        n_triad2 = sum(1 for r in ok_g if int(r["triad_contacts"]) >= 2)
        n_comp = sum(1 for r in ok_g if r["binding_site_class"] == "c7_competitive")
        n_adj = sum(1 for r in ok_g if r["binding_site_class"] == "c7_adjacent")
        n_off = sum(1 for r in ok_g if r["binding_site_class"] == "off_target_backside")
        lines.append(
            f"| `{st}` | {len(ok_g)}/{len(all_g)} | "
            f"{fmt(median(_fvals(ok_g, 'chain_a_plddt_median')), 1)} | "
            f"{fmt(median(_fvals(ok_g, 'chain_a_rmsd_eb31')), 2)} | "
            f"{fmt(median(_fvals(ok_g, 'chain_b_plddt_median')), 1)} | "
            f"{fmt(median(_fvals(ok_g, 'iptm')), 2)} | "
            f"{fmt(median(_fvals(ok_g, 'mean_ipae')), 2)} | "
            f"{n_triad2}/{len(ok_g)} | {n_comp}/{len(ok_g)} | {n_adj}/{len(ok_g)} | {n_off}/{len(ok_g)} |"
        )

    lines.extend(
        [
            "",
            "## Top Ranked Complexes",
            "",
            "| Rank | Design | Status | Class | ipTM | Rank score | Mean iPAE | Min hotspot PAE | Triad (0-3) | Win 651-670 | C7 epi (13) | Fab C7 clashes (<2.5A) | Chain A pLDDT | EB RMSD (A) | Pose med RMSD (A) |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
        ]
    )
    for idx, r in enumerate(present_rows[:20], 1):
        lines.append(
            f"| {idx} | `{r['design_id']}` | `{r['status']}` | `{r['binding_site_class']}` | "
            f"{r['iptm']} | {r['ranking_score']} | {r['mean_ipae']} | {r['min_hotspot_pae']} | "
            f"{r['triad_contacts']}/3 ({r['triad_contact_labels']}) | {r['design_window_contacts']}/20 | "
            f"{r['c7_epitope_contacts']}/13 | {r['fab_c7_clash_atoms_2_5A']} | "
            f"{r['chain_a_plddt_median']} | {r['chain_a_rmsd_eb31']} | {r['pose_rmsd_to_top_median']} |"
        )

    lines.append("")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n")


def main() -> None:
    base_dir = Path(__file__).resolve().parent.parent
    pfemp1_dir = base_dir.parent
    repo_dir = pfemp1_dir.parent

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--af3_out_dir", type=Path, default=base_dir / "05_af3" / "outputs" / "complexes")
    ap.add_argument("--manifest", type=Path, default=base_dir / "inputs" / "manifest.csv")
    ap.add_argument("--residue_map", type=Path, default=base_dir / "inputs" / "residue_map.json")
    ap.add_argument("--crystal_pdb", type=Path, default=pfemp1_dir / "data" / "8VDL.pdb")
    ap.add_argument("--callouts_zip", type=Path, default=repo_dir / "_data" / "callouts38_minibinders.zip")
    ap.add_argument("--lx_pdb_dir", type=Path, default=None, help="Optional directory of original Latent-X PDBs")
    ap.add_argument("--target_id", type=str, default="cidra1-4-hb3var03-hb3")
    ap.add_argument("--contact_cutoff", type=float, default=4.5)
    ap.add_argument("--out_dir", type=Path, default=base_dir / "06_metrics")
    args = ap.parse_args()

    res_map = json.loads(args.residue_map.read_text())
    vdl_atoms = parse_pdb_atoms(args.crystal_pdb, chains={"C", "H", "L"})
    vdl_ca, _ = extract_ca_and_plddt(vdl_atoms, "C")
    fab_pts = [
        pt
        for ch in ("H", "L")
        for pts in extract_heavy_by_res(vdl_atoms, ch).values()
        for pt in pts
    ]
    fab_grid = SpatialGrid(fab_pts, cell_size=4.0)

    ref_binders, ref_source = load_reference_binders(args.callouts_zip, args.lx_pdb_dir)
    manifest_rows = list(csv.DictReader(args.manifest.open(newline="")))

    all_sample_rows: list[dict] = []
    summary_rows: list[dict] = []

    for mrow in manifest_rows:
        design_id = mrow["design_id"]
        pred_id = f"{sanitize_id(design_id)}__{args.target_id}"
        pred_dir = args.af3_out_dir / pred_id
        ref_ca = ref_binders.get(design_id)

        if not pred_dir.exists():
            summary_rows.append(
                {
                    **mrow,
                    "pred_id": pred_id,
                    "af3_status": "missing",
                    "binder_ref_source": ref_source,
                    "n_samples": 0,
                    "chain_a_plddt_mean": "NA",
                    "chain_a_plddt_median": "NA",
                    "chain_a_frac_plddt_ge70": "NA",
                    "eb_ebs_plddt_mean": "NA",
                    "eb_ebs_plddt_median": "NA",
                    "chain_a_rmsd_all76": "NA",
                    "chain_a_rmsd_eb31": "NA",
                    "chain_a_rmsd_dw20": "NA",
                    "chain_b_plddt_mean": "NA",
                    "chain_b_plddt_median": "NA",
                    "binder_rmsd_vs_ref": "NA",
                    "iptm": "NA",
                    "ptm": "NA",
                    "ranking_score": "NA",
                    "chain_pair_iptm_AB": "NA",
                    "chain_pair_pae_min_AB": "NA",
                    "has_clash": "NA",
                    "fraction_disordered": "NA",
                    "mean_ipae": "NA",
                    "contact_ipae": "NA",
                    "min_hotspot_pae": "NA",
                    "d_F655": "NA",
                    "d_F656": "NA",
                    "d_E666": "NA",
                    "triad_contacts": 0,
                    "triad_contact_labels": "none",
                    "design_window_contacts": 0,
                    "design_window_frac": "NA",
                    "min_dist_design_window": "NA",
                    "c7_epitope_contacts": 0,
                    "c7_epitope_frac": "NA",
                    "fab_c7_clash_atoms_2_5A": 0,
                    "fab_c7_overlap_atoms_4_0A": 0,
                    "fab_c7_clash_residues": 0,
                    "min_dist_fab_c7": "NA",
                    "binding_site_class": "missing",
                    "iptm_mean": "NA",
                    "iptm_std": "NA",
                    "iptm_min": "NA",
                    "iptm_max": "NA",
                    "ranking_score_mean": "NA",
                    "triad_contacts_mean": "NA",
                    "frac_samples_triad_ge2": "NA",
                    "frac_samples_c7_competitive": "NA",
                    "pose_rmsd_to_top_median": "NA",
                }
            )
            continue

        top_files, samples = discover_samples(pred_dir, pred_id)
        if top_files is None and not samples:
            raise SystemExit(f"No model CIF files inside {pred_dir}")

        if top_files is None:
            # Fallback to first sample if top-level *_model.cif is absent
            s0 = samples[0]
            top_files = (s0[2], s0[3], s0[4])

        top_m, top_ca_a, top_ca_b = evaluate_model(
            top_files[0],
            top_files[1],
            top_files[2],
            res_map,
            vdl_ca,
            fab_grid,
            ref_ca,
            args.contact_cutoff,
        )

        # Evaluate each seed/sample
        sample_metrics: list[dict] = []
        for seed, samp, mcif, mconf, msum in samples:
            sm, _, _ = evaluate_model(
                mcif,
                mconf,
                msum,
                res_map,
                vdl_ca,
                fab_grid,
                ref_ca,
                args.contact_cutoff,
                top_chain_a_ca=top_ca_a,
                top_chain_b_ca=top_ca_b,
            )
            sample_metrics.append(sm)
            all_sample_rows.append(
                {
                    "design_id": design_id,
                    "pred_id": pred_id,
                    "status": mrow["status"],
                    "seed": seed,
                    "sample": samp,
                    "chain_a_plddt_median": fmt(sm["chain_a_plddt_median"], 2),
                    "eb_ebs_plddt_median": fmt(sm["eb_ebs_plddt_median"], 2),
                    "chain_a_rmsd_eb31": fmt(sm["chain_a_rmsd_eb31"], 3),
                    "chain_b_plddt_median": fmt(sm["chain_b_plddt_median"], 2),
                    "binder_rmsd_vs_ref": fmt(sm["binder_rmsd_vs_ref"], 3),
                    "iptm": fmt(sm["iptm"], 3),
                    "ptm": fmt(sm["ptm"], 3),
                    "ranking_score": fmt(sm["ranking_score"], 3),
                    "mean_ipae": fmt(sm["mean_ipae"], 3),
                    "contact_ipae": fmt(sm["contact_ipae"], 3),
                    "min_hotspot_pae": fmt(sm["min_hotspot_pae"], 3),
                    "d_F655": fmt(sm["d_F655"], 2),
                    "d_F656": fmt(sm["d_F656"], 2),
                    "d_E666": fmt(sm["d_E666"], 2),
                    "triad_contacts": sm["triad_contacts"],
                    "design_window_contacts": sm["design_window_contacts"],
                    "c7_epitope_contacts": sm["c7_epitope_contacts"],
                    "fab_c7_clash_atoms_2_5A": sm["fab_c7_clash_atoms_2_5A"],
                    "fab_c7_overlap_atoms_4_0A": sm["fab_c7_overlap_atoms_4_0A"],
                    "min_dist_fab_c7": fmt(sm["min_dist_fab_c7"], 2),
                    "binding_site_class": sm["binding_site_class"],
                    "pose_rmsd_to_top": fmt(sm["pose_rmsd_to_top"], 3),
                }
            )

        if not sample_metrics:
            sample_metrics = [top_m]

        iptm_vals = [float(s["iptm"]) for s in sample_metrics if float(s["iptm"]) == float(s["iptm"])]
        rank_vals = [float(s["ranking_score"]) for s in sample_metrics if float(s["ranking_score"]) == float(s["ranking_score"])]
        triad_vals = [float(s["triad_contacts"]) for s in sample_metrics]
        pose_vals = [
            float(s["pose_rmsd_to_top"])
            for s in sample_metrics
            if float(s["pose_rmsd_to_top"]) == float(s["pose_rmsd_to_top"])
        ]

        summary_rows.append(
            {
                **mrow,
                "pred_id": pred_id,
                "af3_status": "ok",
                "binder_ref_source": ref_source,
                "n_samples": len(sample_metrics),
                "chain_a_plddt_mean": fmt(top_m["chain_a_plddt_mean"], 2),
                "chain_a_plddt_median": fmt(top_m["chain_a_plddt_median"], 2),
                "chain_a_frac_plddt_ge70": fmt(top_m["chain_a_frac_plddt_ge70"], 3),
                "eb_ebs_plddt_mean": fmt(top_m["eb_ebs_plddt_mean"], 2),
                "eb_ebs_plddt_median": fmt(top_m["eb_ebs_plddt_median"], 2),
                "chain_a_rmsd_all76": fmt(top_m["chain_a_rmsd_all76"], 3),
                "chain_a_rmsd_eb31": fmt(top_m["chain_a_rmsd_eb31"], 3),
                "chain_a_rmsd_dw20": fmt(top_m["chain_a_rmsd_dw20"], 3),
                "chain_b_plddt_mean": fmt(top_m["chain_b_plddt_mean"], 2),
                "chain_b_plddt_median": fmt(top_m["chain_b_plddt_median"], 2),
                "binder_rmsd_vs_ref": fmt(top_m["binder_rmsd_vs_ref"], 3),
                "iptm": fmt(top_m["iptm"], 3),
                "ptm": fmt(top_m["ptm"], 3),
                "ranking_score": fmt(top_m["ranking_score"], 3),
                "chain_pair_iptm_AB": fmt(top_m["chain_pair_iptm_AB"], 3),
                "chain_pair_pae_min_AB": fmt(top_m["chain_pair_pae_min_AB"], 2),
                "has_clash": fmt(top_m["has_clash"], 1),
                "fraction_disordered": fmt(top_m["fraction_disordered"], 3),
                "mean_ipae": fmt(top_m["mean_ipae"], 3),
                "contact_ipae": fmt(top_m["contact_ipae"], 3),
                "min_hotspot_pae": fmt(top_m["min_hotspot_pae"], 3),
                "d_F655": fmt(top_m["d_F655"], 2),
                "d_F656": fmt(top_m["d_F656"], 2),
                "d_E666": fmt(top_m["d_E666"], 2),
                "triad_contacts": top_m["triad_contacts"],
                "triad_contact_labels": top_m["triad_contact_labels"],
                "design_window_contacts": top_m["design_window_contacts"],
                "design_window_frac": fmt(top_m["design_window_frac"], 3),
                "min_dist_design_window": fmt(top_m["min_dist_design_window"], 2),
                "c7_epitope_contacts": top_m["c7_epitope_contacts"],
                "c7_epitope_frac": fmt(top_m["c7_epitope_frac"], 3),
                "fab_c7_clash_atoms_2_5A": top_m["fab_c7_clash_atoms_2_5A"],
                "fab_c7_overlap_atoms_4_0A": top_m["fab_c7_overlap_atoms_4_0A"],
                "fab_c7_clash_residues": top_m["fab_c7_clash_residues"],
                "min_dist_fab_c7": fmt(top_m["min_dist_fab_c7"], 2),
                "binding_site_class": top_m["binding_site_class"],
                "iptm_mean": fmt(mean(iptm_vals), 3),
                "iptm_std": fmt(stdev(iptm_vals), 3),
                "iptm_min": fmt(min(iptm_vals) if iptm_vals else float("nan"), 3),
                "iptm_max": fmt(max(iptm_vals) if iptm_vals else float("nan"), 3),
                "ranking_score_mean": fmt(mean(rank_vals), 3),
                "triad_contacts_mean": fmt(mean(triad_vals), 2),
                "frac_samples_triad_ge2": fmt(
                    sum(1 for x in triad_vals if x >= 2) / len(triad_vals), 3
                ),
                "frac_samples_c7_competitive": fmt(
                    sum(1 for s in sample_metrics if s["binding_site_class"] == "c7_competitive")
                    / len(sample_metrics),
                    3,
                ),
                "pose_rmsd_to_top_median": fmt(median(pose_vals), 3),
            }
        )

    def _sort_key(row: dict) -> tuple:
        cls_rank = CLASS_ORDER.get(row["binding_site_class"], 9)
        triad = int(row["triad_contacts"])
        try:
            iptm_v = float(row["iptm"])
            if iptm_v != iptm_v:
                iptm_v = -1.0
        except ValueError:
            iptm_v = -1.0
        try:
            rs_v = float(row["ranking_score"])
            if rs_v != rs_v:
                rs_v = -1.0
        except ValueError:
            rs_v = -1.0
        return (cls_rank, -triad, -iptm_v, -rs_v, row["design_id"])

    summary_rows.sort(key=_sort_key)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    summary_csv = args.out_dir / "callouts38_af3_summary.csv"
    samples_csv = args.out_dir / "callouts38_af3_all_samples.csv"
    report_md = args.out_dir / "callouts38_af3_report.md"

    if summary_rows:
        with summary_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
            w.writeheader()
            w.writerows(summary_rows)

    sample_fields = [
        "design_id",
        "pred_id",
        "status",
        "seed",
        "sample",
        "chain_a_plddt_median",
        "eb_ebs_plddt_median",
        "chain_a_rmsd_eb31",
        "chain_b_plddt_median",
        "binder_rmsd_vs_ref",
        "iptm",
        "ptm",
        "ranking_score",
        "mean_ipae",
        "contact_ipae",
        "min_hotspot_pae",
        "d_F655",
        "d_F656",
        "d_E666",
        "triad_contacts",
        "design_window_contacts",
        "c7_epitope_contacts",
        "fab_c7_clash_atoms_2_5A",
        "fab_c7_overlap_atoms_4_0A",
        "min_dist_fab_c7",
        "binding_site_class",
        "pose_rmsd_to_top",
    ]
    with samples_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sample_fields)
        w.writeheader()
        w.writerows(all_sample_rows)

    write_markdown_report(report_md, summary_rows, ref_source, args.contact_cutoff, args.af3_out_dir)

    n_ok = sum(1 for r in summary_rows if r["af3_status"] == "ok")
    print(f"Analyzed {n_ok}/{len(summary_rows)} complexes ({len(all_sample_rows)} seed/sample models)")
    print(f"Wrote {summary_csv}")
    print(f"Wrote {samples_csv}")
    print(f"Wrote {report_md}")


if __name__ == "__main__":
    main()
