#!/usr/bin/env python3
"""Compute conformational dynamics observables for apo HB3VAR03 (1-719) MD trajectories.

Pure Python 3 standard library. Reads multi-model PBC-centered protein PDBs alongside
closed and open reference structures and reports per-frame geometry, pocket distances,
NTS-DBLalpha relative shifts, and per-residue CA RMSF in the rigid CIDRalpha1.4 frame.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from prep_apo_pdb import parse_cif_heavy_atoms

Point3 = tuple[float, float, float]
Frame = dict[int, tuple[str, dict[str, Point3]]]

# Rigid CIDRalpha1.4 core scaffold (avoids NTS-DBLalpha 1-467, linker 468-501, and EB/EBS 648-678).
CORE_SCAFFOLD_RESIDS: tuple[int, ...] = tuple(list(range(503, 648)) + list(range(694, 717)))
EB_EBS_RESIDS: tuple[int, ...] = tuple(range(648, 679))
NTS_DBLA_RESIDS: tuple[int, ...] = tuple(range(1, 468))
LINKER_RESIDS: tuple[int, ...] = tuple(range(468, 502))


def _is_hydrogen(atom_name: str, elem: str) -> bool:
    e = elem.strip().upper()
    if e == "H":
        return True
    if e and e != "?":
        return False
    return atom_name.strip().lstrip("0123456789").startswith("H")


def _parse_pdb_models(pdb_path: Path, chain_filter: str = "A") -> list[Frame]:
    """Parse one or more MODEL records from a PDB into {resseq: (resname, {atom: xyz})}."""
    frames: list[Frame] = []
    current: Frame = {}
    saw_model = False

    for line in pdb_path.read_text().splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            saw_model = True
            current = {}
            continue
        if rec == "ENDMDL":
            if current:
                frames.append(current)
            current = {}
            continue
        if rec != "ATOM":
            continue
        atom_name = line[12:16].strip()
        alt_loc = line[16].strip()
        if alt_loc not in ("", "A"):
            continue
        resname = line[17:20].strip()
        chain_id = line[21].strip() or "A"
        if chain_filter and chain_id != chain_filter:
            continue
        elem = line[76:78].strip() if len(line) >= 78 else ""
        if _is_hydrogen(atom_name, elem):
            continue
        rid = int(line[22:26])
        if rid < 1 or rid > 719:
            continue
        xyz: Point3 = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        if rid not in current:
            current[rid] = (resname, {})
        current[rid][1][atom_name] = xyz

    if current and (not saw_model or current not in frames):
        frames.append(current)
    return frames


def load_reference_frame(path: Path) -> Frame:
    """Load a single-structure reference (Chain A 1-719) from mmCIF or PDB."""
    if path.suffix.lower() in (".cif", ".mmcif"):
        chains = parse_cif_heavy_atoms(path)
        if "A" not in chains:
            raise SystemExit(f"Missing Chain A in reference CIF: {path}")
        frame: Frame = {}
        for rid, (resname, alist) in chains["A"].items():
            if 1 <= rid <= 719:
                frame[rid] = (resname, {str(a["name"]): a["xyz"] for a in alist})  # type: ignore[misc]
        return frame
    frames = _parse_pdb_models(path, chain_filter="A")
    if not frames:
        raise SystemExit(f"No protein frames parsed from reference PDB: {path}")
    return frames[0]


def _centroid(pts: list[Point3]) -> Point3:
    n = float(len(pts))
    return (
        sum(p[0] for p in pts) / n,
        sum(p[1] for p in pts) / n,
        sum(p[2] for p in pts) / n,
    )


def _jacobi_max_eigvec_4x4(mat: list[list[float]], max_sweeps: int = 40) -> list[float]:
    """Return unit eigenvector corresponding to the largest eigenvalue of symmetric 4x4 matrix."""
    a = [row[:] for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(max_sweeps):
        best = 0.0
        p, q = 0, 1
        for i in range(4):
            for j in range(i + 1, 4):
                val = abs(a[i][j])
                if val > best:
                    best = val
                    p, q = i, j
        if best < 1e-12:
            break
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        if abs(app - aqq) < 1e-15:
            theta = 0.25 * math.pi if apq >= 0.0 else -0.25 * math.pi
        else:
            theta = 0.5 * math.atan2(2.0 * apq, app - aqq)
        c = math.cos(theta)
        s = math.sin(theta)
        for i in range(4):
            if i == p or i == q:
                continue
            aip, aiq = a[i][p], a[i][q]
            a[i][p] = a[p][i] = c * aip + s * aiq
            a[i][q] = a[q][i] = -s * aip + c * aiq
        a[p][p] = c * c * app + 2.0 * c * s * apq + s * s * aqq
        a[q][q] = s * s * app - 2.0 * c * s * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        for i in range(4):
            vip, viq = v[i][p], v[i][q]
            v[i][p] = c * vip + s * viq
            v[i][q] = -s * vip + c * viq

    best_idx = max(range(4), key=lambda k: a[k][k])
    vec = [v[i][best_idx] for i in range(4)]
    norm = math.sqrt(sum(x * x for x in vec))
    return [x / norm for x in vec]


def _kabsch_transform(
    mobile: list[Point3],
    target: list[Point3],
) -> tuple[Point3, list[list[float]], Point3]:
    """Compute proper rotation R and centroids (c_mob, R, c_tgt) minimizing RMSD(R*(m-c_m)+c_t, t)."""
    if len(mobile) != len(target) or not mobile:
        raise ValueError("Mismatched or empty point sets for superposition")
    cm = _centroid(mobile)
    ct = _centroid(target)

    # Cross-covariance S = sum (m_i - cm) * (t_i - ct)^T
    sxx = sxy = sxz = syx = syy = syz = szx = szy = szz = 0.0
    for (mx, my, mz), (tx, ty, tz) in zip(mobile, target):
        x1, y1, z1 = mx - cm[0], my - cm[1], mz - cm[2]
        x2, y2, z2 = tx - ct[0], ty - ct[1], tz - ct[2]
        sxx += x1 * x2
        sxy += x1 * y2
        sxz += x1 * z2
        syx += y1 * x2
        syy += y1 * y2
        syz += y1 * z2
        szx += z1 * x2
        szy += z1 * y2
        szz += z1 * z2

    # Horn (1987) 4x4 symmetric quaternion matrix for R minimizing ||R*x1 - x2||^2.
    n = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    q0, qx, qy, qz = _jacobi_max_eigvec_4x4(n)
    rot = [
        [1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - q0 * qz), 2.0 * (qx * qz + q0 * qy)],
        [2.0 * (qx * qy + q0 * qz), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - q0 * qx)],
        [2.0 * (qx * qz - q0 * qy), 2.0 * (qy * qz + q0 * qx), 1.0 - 2.0 * (qx * qx + qy * qy)],
    ]
    return cm, rot, ct


def _apply_transform(pt: Point3, cm: Point3, rot: list[list[float]], ct: Point3) -> Point3:
    dx, dy, dz = pt[0] - cm[0], pt[1] - cm[1], pt[2] - cm[2]
    rx = rot[0][0] * dx + rot[0][1] * dy + rot[0][2] * dz + ct[0]
    ry = rot[1][0] * dx + rot[1][1] * dy + rot[1][2] * dz + ct[1]
    rz = rot[2][0] * dx + rot[2][1] * dy + rot[2][2] * dz + ct[2]
    return (rx, ry, rz)


def _ca_points(frame: Frame, resids: tuple[int, ...]) -> list[Point3]:
    return [frame[r][1]["CA"] for r in resids]


def _kabsch_rmsd(mobile: list[Point3], target: list[Point3]) -> float:
    cm, rot, ct = _kabsch_transform(mobile, target)
    sq = 0.0
    for m, t in zip(mobile, target):
        tm = _apply_transform(m, cm, rot, ct)
        dx, dy, dz = tm[0] - t[0], tm[1] - t[1], tm[2] - t[2]
        sq += dx * dx + dy * dy + dz * dz
    return math.sqrt(sq / len(mobile))


def _min_heavy_atom_dist(frame: Frame, res_a: int, res_b_list: tuple[int, ...]) -> float:
    atoms_a = list(frame[res_a][1].values())
    best_sq = float("inf")
    for rb in res_b_list:
        for bx, by, bz in frame[rb][1].values():
            for ax, ay, az in atoms_a:
                dx = ax - bx
                dy = ay - by
                dz = az - bz
                d2 = dx * dx + dy * dy + dz * dz
                if d2 < best_sq:
                    best_sq = d2
    return math.sqrt(best_sq)


def _region_label(resseq: int) -> str:
    if resseq <= 467:
        return "NTS-DBLalpha"
    if resseq <= 501:
        return "Linker_468_501"
    if 648 <= resseq <= 678:
        return "EB_EBS_648_678"
    return "CIDRalpha1.4_core"


def analyze_trajectory(
    label: str,
    frames: list[Frame],
    closed_ref: Frame,
    open_ref: Frame,
    dt_ps: float,
) -> tuple[list[dict[str, object]], dict[str, object], list[dict[str, object]]]:
    """Compute per-frame observables, trajectory summary, and scaffold-aligned CA RMSF."""
    if not frames:
        raise SystemExit(f"Trajectory {label} has zero frames")

    closed_scaf = _ca_points(closed_ref, CORE_SCAFFOLD_RESIDS)
    open_scaf = _ca_points(open_ref, CORE_SCAFFOLD_RESIDS)
    closed_eb = _ca_points(closed_ref, EB_EBS_RESIDS)
    open_eb = _ca_points(open_ref, EB_EBS_RESIDS)
    closed_nts_centroid = _centroid(_ca_points(closed_ref, NTS_DBLA_RESIDS))
    open_nts_centroid = _centroid(_ca_points(open_ref, NTS_DBLA_RESIDS))

    # Align frame 0 onto open_ref scaffold as reference for linker RMSD and RMSF accumulation.
    f0_scaf = _ca_points(frames[0], CORE_SCAFFOLD_RESIDS)
    cm0, rot0, ct0 = _kabsch_transform(f0_scaf, open_scaf)
    f0_linker_in_open = [
        _apply_transform(pt, cm0, rot0, ct0) for pt in _ca_points(frames[0], LINKER_RESIDS)
    ]

    aligned_ca_history: dict[int, list[Point3]] = {r: [] for r in range(1, 720)}
    frame_rows: list[dict[str, object]] = []

    for f_idx, frame in enumerate(frames):
        time_ns = (f_idx * dt_ps) / 1000.0
        ca_655 = frame[655][1]["CA"]
        ca_666 = frame[666][1]["CA"]
        ca_f655_e666 = math.dist(ca_655, ca_666)

        eb_pts = _ca_points(frame, EB_EBS_RESIDS)
        eb_rmsd_open = _kabsch_rmsd(eb_pts, open_eb)
        eb_rmsd_closed = _kabsch_rmsd(eb_pts, closed_eb)

        scaf_pts = _ca_points(frame, CORE_SCAFFOLD_RESIDS)
        cm_c, rot_c, ct_c = _kabsch_transform(scaf_pts, closed_scaf)
        cm_o, rot_o, ct_o = _kabsch_transform(scaf_pts, open_scaf)

        nts_pts = _ca_points(frame, NTS_DBLA_RESIDS)
        nts_cent_in_closed = _centroid([_apply_transform(p, cm_c, rot_c, ct_c) for p in nts_pts])
        nts_cent_in_open = _centroid([_apply_transform(p, cm_o, rot_o, ct_o) for p in nts_pts])
        nts_shift_closed = math.dist(nts_cent_in_closed, closed_nts_centroid)
        nts_shift_open = math.dist(nts_cent_in_open, open_nts_centroid)

        d652_min = _min_heavy_atom_dist(frame, 652, NTS_DBLA_RESIDS)
        f655_min = _min_heavy_atom_dist(frame, 655, NTS_DBLA_RESIDS)

        linker_in_open = [_apply_transform(p, cm_o, rot_o, ct_o) for p in _ca_points(frame, LINKER_RESIDS)]
        linker_rmsd = math.sqrt(
            sum(
                (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
                for a, b in zip(linker_in_open, f0_linker_in_open)
            )
            / len(f0_linker_in_open)
        )

        for r in range(1, 720):
            aligned_ca_history[r].append(_apply_transform(frame[r][1]["CA"], cm_o, rot_o, ct_o))

        frame_rows.append(
            {
                "traj": label,
                "frame": f_idx,
                "time_ns": round(time_ns, 3),
                "ca_f655_e666_A": round(ca_f655_e666, 3),
                "eb_ebs_rmsd_vs_open_A": round(eb_rmsd_open, 3),
                "eb_ebs_rmsd_vs_closed_A": round(eb_rmsd_closed, 3),
                "nts_dbla_shift_vs_closed_A": round(nts_shift_closed, 3),
                "nts_dbla_shift_vs_open_A": round(nts_shift_open, 3),
                "d652_nts_min_A": round(d652_min, 3),
                "f655_nts_min_A": round(f655_min, 3),
                "linker_468_501_rmsd_A": round(linker_rmsd, 3),
            }
        )

    summary_row: dict[str, object] = {
        "traj": label,
        "n_frames": len(frame_rows),
        "total_ns": frame_rows[-1]["time_ns"],
    }
    for col in (
        "ca_f655_e666_A",
        "eb_ebs_rmsd_vs_open_A",
        "eb_ebs_rmsd_vs_closed_A",
        "nts_dbla_shift_vs_closed_A",
        "nts_dbla_shift_vs_open_A",
        "d652_nts_min_A",
        "f655_nts_min_A",
        "linker_468_501_rmsd_A",
    ):
        vals = [float(r[col]) for r in frame_rows]
        mean = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / len(vals))
        summary_row[f"{col}_t0"] = round(vals[0], 3)
        summary_row[f"{col}_mean"] = round(mean, 3)
        summary_row[f"{col}_sd"] = round(sd, 3)
        summary_row[f"{col}_min"] = round(min(vals), 3)
        summary_row[f"{col}_max"] = round(max(vals), 3)

    rmsf_rows: list[dict[str, object]] = []
    for r in range(1, 720):
        pts = aligned_ca_history[r]
        mean_pt = _centroid(pts)
        msf = sum(
            (p[0] - mean_pt[0]) ** 2 + (p[1] - mean_pt[1]) ** 2 + (p[2] - mean_pt[2]) ** 2
            for p in pts
        ) / len(pts)
        rmsf_rows.append(
            {
                "traj": label,
                "resseq": r,
                "resname": frames[0][r][0],
                "region": _region_label(r),
                "ca_rmsf_A": round(math.sqrt(msf), 3),
            }
        )

    return frame_rows, summary_row, rmsf_rows


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--closed_ref", type=Path, required=True, help="Closed reference CIF or PDB")
    ap.add_argument("--open_ref", type=Path, required=True, help="Open reference CIF or PDB")
    ap.add_argument(
        "--traj",
        action="append",
        required=True,
        help="Trajectory spec in <label>=<multi_model_pdb_path> form (repeatable)",
    )
    ap.add_argument(
        "--dt_ps",
        type=float,
        default=200.0,
        help="Time spacing between exported PDB frames in ps (default 200.0 for -skip 10 at 20 ps)",
    )
    ap.add_argument("--out_dir", type=Path, required=True, help="Output directory for CSV tables")
    args = ap.parse_args()

    closed_ref = load_reference_frame(args.closed_ref)
    open_ref = load_reference_frame(args.open_ref)

    all_frames: list[dict[str, object]] = []
    all_summaries: list[dict[str, object]] = []
    all_rmsf: list[dict[str, object]] = []

    for spec in args.traj:
        if "=" not in spec:
            raise SystemExit(f"Expected <label>=<pdb_path> for --traj, got {spec}")
        label, pdb_str = spec.split("=", 1)
        pdb_path = Path(pdb_str)
        if not pdb_path.exists():
            raise SystemExit(f"Missing trajectory PDB for {label}: {pdb_path}")
        frames = _parse_pdb_models(pdb_path, chain_filter="A")
        f_rows, s_row, r_rows = analyze_trajectory(label, frames, closed_ref, open_ref, args.dt_ps)
        all_frames.extend(f_rows)
        all_summaries.append(s_row)
        all_rmsf.extend(r_rows)
        print(
            f"{label}: {s_row['n_frames']} frames ({s_row['total_ns']} ns) | "
            f"CA(F655-E666)={s_row['ca_f655_e666_A_mean']}+/-{s_row['ca_f655_e666_A_sd']} A | "
            f"EB_vs_open={s_row['eb_ebs_rmsd_vs_open_A_mean']} A | "
            f"NTS_shift_vs_closed={s_row['nts_dbla_shift_vs_closed_A_mean']} A | "
            f"D652_min={s_row['d652_nts_min_A_mean']} A"
        )

    _write_csv(args.out_dir / "apo_trajectory_metrics.csv", all_frames)
    _write_csv(args.out_dir / "apo_summary.csv", all_summaries)
    _write_csv(args.out_dir / "apo_rmsf.csv", all_rmsf)
    print(f"Wrote CSVs to {args.out_dir}")


if __name__ == "__main__":
    main()
