#!/usr/bin/env python3
"""Check geometric progress and helical integrity across an SMD trajectory.

Pure Python 3 standard library. Reads a multi-model PDB trajectory (--smd_pdb) along with
open and closed HB3VAR03 1-719 reference structures (--open_ref, --closed_ref), computes
xi_core, d_dbl_core, rigid-core-aligned EB/EBS CA-RMSDs, EB/EBS vector angles against core
helix 1, and alpha-helical O(i)...N(i+4) hydrogen-bond fractions, and summarizes key frames.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

CORE_FIT_RES: list[int] = list(range(503, 648)) + list(range(694, 717))
EB_EBS_RES: list[int] = list(range(648, 679))


def load_bb_models(pdb_path: Path) -> list[dict[tuple[int, str], tuple[float, float, float]]]:
    """Load per-model {(resnum, atom_name): (x, y, z)} for CA, N, and O atoms."""
    models: list[dict[tuple[int, str], tuple[float, float, float]]] = []
    cur: dict[tuple[int, str], tuple[float, float, float]] = {}
    for line in pdb_path.read_text().splitlines():
        if line.startswith("MODEL"):
            cur = {}
        elif line.startswith("ENDMDL"):
            if cur:
                models.append(cur)
                cur = {}
        elif line.startswith("ATOM"):
            atom = line[12:16].strip()
            if atom in ("CA", "N", "O"):
                resnum = int(line[22:26])
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                cur[(resnum, atom)] = xyz
    if cur:
        models.append(cur)
    if not models:
        raise SystemExit(f"No ATOM coordinates loaded from {pdb_path}")
    return models


def _ca_com(frame: dict[tuple[int, str], tuple[float, float, float]], r_lo: int, r_hi: int) -> tuple[float, float, float]:
    n = r_hi - r_lo + 1
    return (
        sum(frame[(r, "CA")][0] for r in range(r_lo, r_hi + 1)) / n,
        sum(frame[(r, "CA")][1] for r in range(r_lo, r_hi + 1)) / n,
        sum(frame[(r, "CA")][2] for r in range(r_lo, r_hi + 1)) / n,
    )


def _sub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dist_a(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _angle_deg(u: tuple[float, float, float], v: tuple[float, float, float]) -> float:
    nu = math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2)
    nv = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    if nu == 0.0 or nv == 0.0:
        return math.nan
    cos_t = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_t))))


def _kabsch_rotation(
    pts_p: list[tuple[float, float, float]],
    pts_q: list[tuple[float, float, float]],
) -> tuple[list[list[float]], list[float], list[float]]:
    """Compute optimal rotation R (3x3) and centroids mapping pts_p onto pts_q."""
    n = len(pts_p)
    cp = [sum(p[i] for p in pts_p) / n for i in range(3)]
    cq = [sum(q[i] for q in pts_q) / n for i in range(3)]
    pc = [[p[i] - cp[i] for i in range(3)] for p in pts_p]
    qc = [[q[i] - cq[i] for i in range(3)] for q in pts_q]

    s = [[sum(pc[k][i] * qc[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    sxx, sxy, sxz = s[0]
    syx, syy, syz = s[1]
    szx, szy, szz = s[2]
    mat_n = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    vec = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(50):
        p_idx, q_idx, mx = 0, 1, 0.0
        for i in range(4):
            for j in range(i + 1, 4):
                if abs(mat_n[i][j]) > mx:
                    mx = abs(mat_n[i][j])
                    p_idx, q_idx = i, j
        if mx < 1e-12:
            break
        diff = mat_n[q_idx][q_idx] - mat_n[p_idx][p_idx]
        apq = mat_n[p_idx][q_idx]
        if abs(apq) < 1e-30:
            t = 0.0
        else:
            phi = diff / (2.0 * apq)
            t = (1.0 / (abs(phi) + math.sqrt(phi * phi + 1.0))) * (1.0 if phi >= 0 else -1.0)
        c = 1.0 / math.sqrt(1.0 + t * t)
        sn = t * c
        tau = sn / (1.0 + c)
        h = t * apq
        mat_n[p_idx][p_idx] -= h
        mat_n[q_idx][q_idx] += h
        mat_n[p_idx][q_idx] = mat_n[q_idx][p_idx] = 0.0
        for r in range(4):
            if r != p_idx and r != q_idx:
                arp, arq = mat_n[r][p_idx], mat_n[r][q_idx]
                mat_n[r][p_idx] = mat_n[p_idx][r] = arp - sn * (arq + tau * arp)
                mat_n[r][q_idx] = mat_n[q_idx][r] = arq + sn * (arp - tau * arq)
        for r in range(4):
            vrp, vrq = vec[r][p_idx], vec[r][q_idx]
            vec[r][p_idx] = vrp - sn * (vrq + tau * vrp)
            vec[r][q_idx] = vrq + sn * (vrp - tau * vrq)

    best = max(range(4), key=lambda i: mat_n[i][i])
    qw, qx, qy, qz = [vec[r][best] for r in range(4)]
    rot = [
        [1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - qz * qw), 2.0 * (qx * qz + qy * qw)],
        [2.0 * (qx * qy + qz * qw), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - qx * qw)],
        [2.0 * (qx * qz - qy * qw), 2.0 * (qy * qz + qx * qw), 1.0 - 2.0 * (qx * qx + qy * qy)],
    ]
    rot_t = [[rot[j][i] for j in range(3)] for i in range(3)]

    def _fit_err(rm: list[list[float]]) -> float:
        err2 = 0.0
        for p, q in zip(pc, qc):
            pr = [sum(rm[i][j] * p[j] for j in range(3)) for i in range(3)]
            err2 += sum((pr[i] - q[i]) ** 2 for i in range(3))
        return err2

    if _fit_err(rot_t) < _fit_err(rot):
        rot = rot_t
    return rot, cp, cq


def core_aligned_eb_rmsd(
    frame: dict[tuple[int, str], tuple[float, float, float]],
    ref: dict[tuple[int, str], tuple[float, float, float]],
) -> float:
    """Superimpose frame onto ref on CORE_FIT_RES CAs and return EB/EBS (648-678) CA-RMSD (A)."""
    pts_p = [frame[(r, "CA")] for r in CORE_FIT_RES]
    pts_q = [ref[(r, "CA")] for r in CORE_FIT_RES]
    rot, cp, cq = _kabsch_rotation(pts_p, pts_q)
    sq_sum = 0.0
    for r in EB_EBS_RES:
        p = frame[(r, "CA")]
        q = ref[(r, "CA")]
        pc = [p[i] - cp[i] for i in range(3)]
        pr = [sum(rot[i][j] * pc[j] for j in range(3)) + cq[i] for i in range(3)]
        sq_sum += sum((pr[i] - q[i]) ** 2 for i in range(3))
    return math.sqrt(sq_sum / len(EB_EBS_RES))


def helix_hb_frac(frame: dict[tuple[int, str], tuple[float, float, float]], r_lo: int, r_hi: int) -> float:
    """Fraction of helical i->i+4 backbone O..N pairs within 3.5 A."""
    tot = 0
    hits = 0
    for r in range(r_lo, r_hi - 3):
        if (r, "O") in frame and (r + 4, "N") in frame:
            tot += 1
            if _dist_a(frame[(r, "O")], frame[(r + 4, "N")]) <= 3.5:
                hits += 1
    return hits / tot if tot else 0.0


def measure_frame(
    frame: dict[tuple[int, str], tuple[float, float, float]],
    open_ref: dict[tuple[int, str], tuple[float, float, float]],
    closed_ref: dict[tuple[int, str], tuple[float, float, float]],
) -> dict[str, float]:
    """Compute all v2 collective variables and helical integrity diagnostics on one frame."""
    hp = _ca_com(frame, 655, 668)
    ch3 = _ca_com(frame, 702, 709)
    ch1 = _ca_com(frame, 573, 580)
    dbl = _ca_com(frame, 320, 365)

    da_nm = _dist_a(hp, ch3) / 10.0
    db_nm = _dist_a(hp, ch1) / 10.0
    xi_core_nm = da_nm - db_nm
    d_dbl_core_nm = _dist_a(dbl, ch1) / 10.0

    v_ch1 = _sub(_ca_com(frame, 582, 589), _ca_com(frame, 569, 576))
    v_eb = _sub(_ca_com(frame, 657, 661), _ca_com(frame, 650, 654))
    v_ebs = _sub(_ca_com(frame, 673, 678), _ca_com(frame, 665, 670))

    return {
        "xi_core_nm": xi_core_nm,
        "d_dbl_core_nm": d_dbl_core_nm,
        "core_eb_rmsd_open_a": core_aligned_eb_rmsd(frame, open_ref),
        "core_eb_rmsd_closed_a": core_aligned_eb_rmsd(frame, closed_ref),
        "ang_eb_ch1_deg": _angle_deg(v_eb, v_ch1),
        "ang_ebs_ch1_deg": _angle_deg(v_ebs, v_ch1),
        "eb_helix_frac": helix_hb_frac(frame, 648, 661),
        "ebs_helix_frac": helix_hb_frac(frame, 664, 678),
    }


def _fmt_row(label: str, m: dict[str, float]) -> str:
    return (
        f"{label:16s} | xi={m['xi_core_nm']:+6.3f} nm | d_dbl={m['d_dbl_core_nm']:5.3f} nm | "
        f"RMSD(op/cl)={m['core_eb_rmsd_open_a']:5.2f}/{m['core_eb_rmsd_closed_a']:5.2f} A | "
        f"ang(EB/EBS)={m['ang_eb_ch1_deg']:5.1f}/{m['ang_ebs_ch1_deg']:5.1f} deg | "
        f"helix(EB/EBS)={m['eb_helix_frac']:4.2f}/{m['ebs_helix_frac']:4.2f}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--smd_pdb", type=Path, required=True, help="Multi-model SMD trajectory PDB (e.g., smd_protein_101f.pdb)")
    ap.add_argument("--open_ref", type=Path, required=True, help="Open HB3VAR03 1-719 reference PDB")
    ap.add_argument("--closed_ref", type=Path, required=True, help="Closed HB3VAR03 1-719 reference PDB")
    ap.add_argument("--out_csv", type=Path, default=None, help="Optional output CSV path for per-frame metrics")
    args = ap.parse_args()

    open_ref = load_bb_models(args.open_ref)[0]
    closed_ref = load_bb_models(args.closed_ref)[0]
    smd_frames = load_bb_models(args.smd_pdb)

    rows: list[dict[str, object]] = []
    metrics_list: list[dict[str, float]] = []
    for idx, frame in enumerate(smd_frames):
        m = measure_frame(frame, open_ref, closed_ref)
        metrics_list.append(m)
        row: dict[str, object] = {"frame": idx}
        for k, v in m.items():
            row[k] = round(v, 4)
        rows.append(row)

    if args.out_csv is not None:
        args.out_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.out_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    best_idx = min(range(len(metrics_list)), key=lambda i: metrics_list[i]["core_eb_rmsd_closed_a"])
    mid_idx = len(metrics_list) // 2

    print(_fmt_row("open_ref", measure_frame(open_ref, open_ref, closed_ref)))
    print(_fmt_row("closed_ref", measure_frame(closed_ref, open_ref, closed_ref)))
    print("-" * 116)
    print(_fmt_row(f"smd_start(f=0)", metrics_list[0]))
    print(_fmt_row(f"smd_mid(f={mid_idx})", metrics_list[mid_idx]))
    print(_fmt_row(f"smd_best(f={best_idx})", metrics_list[best_idx]))
    print(_fmt_row(f"smd_end(f={len(metrics_list)-1})", metrics_list[-1]))


if __name__ == "__main__":
    main()
