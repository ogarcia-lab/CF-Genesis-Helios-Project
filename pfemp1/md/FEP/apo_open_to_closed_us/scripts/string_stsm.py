#!/usr/bin/env python3
"""Pure Python 3 stdlib helper for the 6D swarms-of-trajectories string method (STSM).

Six collective variables (HB3VAR03 1-719 CA center-of-mass distances, in nm):
  1. d_turn_ch3  = COM(659-664) -- COM(702-709)
  2. d_ebsN_ch1  = COM(665-670) -- COM(573-580)
  3. d_eb_ebsN   = COM(652-657) -- COM(665-670)
  4. d_eb_ebsC   = COM(652-657) -- COM(672-677)
  5. d_dbl_ch1   = COM(320-365) -- COM(573-580)
  6. d_dbl_ch3   = COM(320-365) -- COM(702-709)

Subcommands:
  init    Compute initial 21-image string CSV from equilibrated window .gro files.
  stamp   Stamp a relax MDP template with a window's 6 target distances and force constant.
  update  Compute mean swarm displacement <z(dt) - z(0)>, step old centers by alpha * drift
          with endpoints fixed, reparametrize LAST by 6D arc length, write the next string
          CSV, and append convergence.csv.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

CV_NAMES = ("d_turn_ch3", "d_ebsN_ch1", "d_eb_ebsN", "d_eb_ebsC", "d_dbl_ch1", "d_dbl_ch3")
CV_GROUPS = {
    "TURN": (659, 664),
    "EB": (652, 657),
    "EBS_N": (665, 670),
    "EBS_C": (672, 677),
    "CH3": (702, 709),
    "CH1": (573, 580),
    "DBL": (320, 365),
}
CV_PAIRS = (
    ("TURN", "CH3"),
    ("EBS_N", "CH1"),
    ("EB", "EBS_N"),
    ("EB", "EBS_C"),
    ("DBL", "CH1"),
    ("DBL", "CH3"),
)
TOKENS = ("__X1__", "__X2__", "__X3__", "__X4__", "__X5__", "__X6__")


def parse_gro_ca_coords(gro_path: Path) -> dict[int, tuple[float, float, float]]:
    lines = gro_path.read_text().splitlines()
    if len(lines) < 3:
        raise SystemExit(f"Malformed .gro file: {gro_path}")
    n_atoms = int(lines[1].strip())
    ca_coords: dict[int, tuple[float, float, float]] = {}
    for line in lines[2 : 2 + n_atoms]:
        resnr = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        if resname in ("SOL", "HOH", "NA", "CL", "NA+", "CL-", "K"):
            continue
        if 1 <= resnr <= 719 and atomname == "CA":
            x = float(line[20:28])
            y = float(line[28:36])
            z = float(line[36:44])
            ca_coords[resnr] = (x, y, z)
    return ca_coords


def group_com(ca_coords: dict[int, tuple[float, float, float]], r_lo: int, r_hi: int) -> tuple[float, float, float]:
    pts = [ca_coords[r] for r in range(r_lo, r_hi + 1)]
    n = float(len(pts))
    return (
        sum(p[0] for p in pts) / n,
        sum(p[1] for p in pts) / n,
        sum(p[2] for p in pts) / n,
    )


def dist3(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def measure_gro_cvs(gro_path: Path) -> list[float]:
    ca_coords = parse_gro_ca_coords(gro_path)
    coms = {name: group_com(ca_coords, r_lo, r_hi) for name, (r_lo, r_hi) in CV_GROUPS.items()}
    return [dist3(coms[g1], coms[g2]) for g1, g2 in CV_PAIRS]


def load_string_csv(path: Path) -> list[tuple[str, list[float]]]:
    rows: list[tuple[str, list[float]]] = []
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            rows.append((r["win_id"], [float(r[name]) for name in CV_NAMES]))
    return rows


def write_string_csv(path: Path, rows: list[tuple[str, list[float]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["win_id", *CV_NAMES])
        for win_id, vec in rows:
            w.writerow([win_id, *[f"{v:.5f}" for v in vec]])


def read_pullx_first_and_last(xvg_path: Path) -> tuple[list[float], list[float]]:
    first: list[float] | None = None
    last: list[float] | None = None
    for line in xvg_path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        vals = [float(tok) for tok in s.split()]
        if len(vals) < 1 + len(CV_NAMES):
            raise SystemExit(f"Expected >= {1 + len(CV_NAMES)} columns in {xvg_path}, got {len(vals)}")
        vec = vals[1 : 1 + len(CV_NAMES)]
        if first is None:
            first = vec
        last = vec
    if first is None or last is None:
        raise SystemExit(f"No data rows found in {xvg_path}")
    return first, last


def vec_dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def reparametrize_equal_arclength(points: list[list[float]]) -> tuple[list[list[float]], float]:
    n = len(points)
    arc = [0.0]
    for i in range(1, n):
        arc.append(arc[-1] + vec_dist(points[i], points[i - 1]))
    total_len = arc[-1]
    if total_len <= 0.0:
        return [list(p) for p in points], 0.0

    new_pts: list[list[float]] = [list(points[0])]
    for i in range(1, n - 1):
        target_s = total_len * (i / float(n - 1))
        j = 1
        while j < n - 1 and arc[j] < target_s:
            j += 1
        s0, s1 = arc[j - 1], arc[j]
        frac = 0.0 if s1 <= s0 else (target_s - s0) / (s1 - s0)
        interp = [points[j - 1][d] + frac * (points[j][d] - points[j - 1][d]) for d in range(len(points[0]))]
        new_pts.append(interp)
    new_pts.append(list(points[-1]))
    return new_pts, total_len


def cmd_init(args: argparse.Namespace) -> None:
    rows: list[tuple[str, list[float]]] = []
    for i in range(1, args.n_windows + 1):
        win_id = f"w{i:02d}"
        gro = args.windows_dir / win_id / args.gro_name
        if not gro.exists():
            raise SystemExit(f"Missing starting .gro for {win_id}: {gro}")
        rows.append((win_id, measure_gro_cvs(gro)))
    # Reparametrize initial curve evenly by 6D arc length while pinning open/closed endpoints.
    reparam, total_len = reparametrize_equal_arclength([v for _, v in rows])
    out_rows = [(win_id, vec) for (win_id, _), vec in zip(rows, reparam)]
    write_string_csv(args.out_csv, out_rows)
    print(f"Wrote initial {len(out_rows)}-image string to {args.out_csv} (arc length = {total_len:.4f} nm)")


def cmd_stamp(args: argparse.Namespace) -> None:
    rows = dict(load_string_csv(args.string_csv))
    if args.win_id not in rows:
        raise SystemExit(f"Window {args.win_id} not found in {args.string_csv}")
    vals = rows[args.win_id]
    text = args.template.read_text()
    for tok, val in zip(TOKENS, vals):
        text = text.replace(tok, f"{val:.5f}")
    text = text.replace("__K_RELAX__", f"{args.k_relax:.1f}")
    if "__" in text:
        raise SystemExit(f"Unresolved template token remaining when stamping {args.out_mdp}")
    args.out_mdp.parent.mkdir(parents=True, exist_ok=True)
    args.out_mdp.write_text(text)


def cmd_update(args: argparse.Namespace) -> None:
    old_rows = load_string_csv(args.prev_csv)
    n = len(old_rows)
    drifted: list[list[float]] = []
    drift_mags: list[float] = []

    for idx, (win_id, old_vec) in enumerate(old_rows):
        if idx == 0 or idx == n - 1:
            # Keep open and closed equilibrium endpoints fixed.
            drifted.append(list(old_vec))
            continue
        win_dir = args.iter_dir / win_id
        disps: list[list[float]] = []
        for m in range(1, args.m_swarms + 1):
            xvg = win_dir / f"swarm_{m:02d}_pullx.xvg"
            if not xvg.exists():
                raise SystemExit(f"Missing swarm pullx file: {xvg}")
            z0, z1 = read_pullx_first_and_last(xvg)
            disps.append([z1[d] - z0[d] for d in range(len(CV_NAMES))])
        mean_disp = [sum(dp[d] for dp in disps) / float(len(disps)) for d in range(len(CV_NAMES))]
        drift_mags.append(vec_dist(mean_disp, [0.0] * len(CV_NAMES)))
        # Apply damping alpha to the drift step BEFORE arc-length reparametrization.
        stepped = [old_vec[d] + args.alpha * mean_disp[d] for d in range(len(CV_NAMES))]
        drifted.append(stepped)

    # Reparametrize LAST so the output string stays strictly equidistant in 6D arc length.
    reparam, total_len = reparametrize_equal_arclength(drifted)
    new_rows: list[tuple[str, list[float]]] = []
    shifts: list[float] = []
    for idx, ((win_id, old_vec), new_vec) in enumerate(zip(old_rows, reparam)):
        if 0 < idx < n - 1:
            shifts.append(vec_dist(new_vec, old_vec))
        new_rows.append((win_id, new_vec))

    write_string_csv(args.out_csv, new_rows)
    rms_drift = math.sqrt(sum(d * d for d in drift_mags) / float(len(drift_mags))) if drift_mags else 0.0
    rms_shift = math.sqrt(sum(s * s for s in shifts) / float(len(shifts))) if shifts else 0.0
    max_shift = max(shifts) if shifts else 0.0

    args.conv_csv.parent.mkdir(parents=True, exist_ok=True)
    write_hdr = not args.conv_csv.exists()
    with args.conv_csv.open("a", newline="") as f:
        w = csv.writer(f)
        if write_hdr:
            w.writerow(["iter", "arc_length_nm", "rms_drift_nm", "rms_shift_nm", "max_shift_nm", "alpha", "m_swarms"])
        w.writerow([
            args.iter_idx,
            f"{total_len:.5f}",
            f"{rms_drift:.5f}",
            f"{rms_shift:.5f}",
            f"{max_shift:.5f}",
            f"{args.alpha:.3f}",
            args.m_swarms,
        ])

    print(
        f"Updated iter {args.iter_idx:02d}: arc_length={total_len:.4f} nm  "
        f"rms_drift={rms_drift:.4f} nm  rms_shift={rms_shift:.4f} nm  max_shift={max_shift:.4f} nm"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_init = sub.add_parser("init", help="Build initial string CSV from window .gro files")
    p_init.add_argument("--windows_dir", type=Path, required=True)
    p_init.add_argument("--gro_name", default="equi.gro")
    p_init.add_argument("--n_windows", type=int, default=21)
    p_init.add_argument("--out_csv", type=Path, required=True)
    p_init.set_defaults(func=cmd_init)

    p_stamp = sub.add_parser("stamp", help="Stamp string_relax.mdp for one window")
    p_stamp.add_argument("--template", type=Path, required=True)
    p_stamp.add_argument("--string_csv", type=Path, required=True)
    p_stamp.add_argument("--win_id", required=True)
    p_stamp.add_argument("--k_relax", type=float, default=4000.0)
    p_stamp.add_argument("--out_mdp", type=Path, required=True)
    p_stamp.set_defaults(func=cmd_stamp)

    p_upd = sub.add_parser("update", help="Average swarm displacements and reparametrize string")
    p_upd.add_argument("--prev_csv", type=Path, required=True)
    p_upd.add_argument("--iter_dir", type=Path, required=True)
    p_upd.add_argument("--iter_idx", type=int, required=True)
    p_upd.add_argument("--m_swarms", type=int, default=10)
    p_upd.add_argument("--alpha", type=float, default=0.5)
    p_upd.add_argument("--out_csv", type=Path, required=True)
    p_upd.add_argument("--conv_csv", type=Path, required=True)
    p_upd.set_defaults(func=cmd_update)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
