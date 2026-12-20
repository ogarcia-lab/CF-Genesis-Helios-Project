#!/usr/bin/env python3
"""Select SMD timestamps closest to each umbrella window target xi_core and emit window .mdp files.

Pure Python 3 standard library. Reads 01-smd/smd_pullx.xvg (col 0 = time ps, col 3 = xi_core nm,
col 4 = d_dbl_core nm) and inputs/windows_20.csv, verifies monotonic coverage within max_gap_nm,
writes 01-smd/window_seed_times.csv, and writes 02-windows/wXX/us.mdp from template.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_pullx_xvg(xvg_path: Path) -> list[tuple[float, float, float]]:
    """Parse (time_ps, xi_core_nm, d_dbl_nm) rows from GROMACS 4-coord pullx.xvg."""
    rows: list[tuple[float, float, float]] = []
    for raw in xvg_path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith(("#", "@")):
            continue
        parts = s.split()
        if len(parts) < 5:
            raise SystemExit(f"Expected >= 5 columns (time, x1, x2, x3, x4) in {xvg_path}, got: {s}")
        t_ps = float(parts[0])
        xi_nm = float(parts[3])
        d_dbl_nm = float(parts[4])
        rows.append((t_ps, xi_nm, d_dbl_nm))
    if not rows:
        raise SystemExit(f"No numeric data rows parsed from {xvg_path}")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pullx", type=Path, required=True)
    ap.add_argument("--windows_csv", type=Path, required=True)
    ap.add_argument("--mdp_template", type=Path, required=True)
    ap.add_argument("--windows_dir", type=Path, required=True)
    ap.add_argument("--seed_csv", type=Path, required=True)
    ap.add_argument("--max_gap_nm", type=float, default=0.15)
    ap.add_argument(
        "--snap_ps",
        type=float,
        default=10.0,
        help="SMD trajectory frame spacing (ps) if restricting seeds to saved .xtc frames (0 = any pullx timestamp)",
    )
    args = ap.parse_args()

    trace = parse_pullx_xvg(args.pullx)
    if args.snap_ps > 0:
        trace = [row for row in trace if abs(row[0] - round(row[0] / args.snap_ps) * args.snap_ps) < 1e-4]
        if not trace:
            raise SystemExit(f"No pullx rows matched snap_ps={args.snap_ps} in {args.pullx}")

    template_txt = args.mdp_template.read_text()
    win_rows = list(csv.DictReader(args.windows_csv.open(newline="")))
    if not win_rows:
        raise SystemExit(f"Empty windows CSV: {args.windows_csv}")

    seed_records: list[dict[str, object]] = []
    for row in win_rows:
        wid = row["win_id"]
        xi_target = float(row["xi_target_nm"])
        k_force = float(row["k_kj_mol_nm2"])

        best_row = min(trace, key=lambda r: abs(r[1] - xi_target))
        t_seed, xi_actual, d_dbl_actual = best_row
        gap = abs(xi_actual - xi_target)
        if gap > args.max_gap_nm:
            raise SystemExit(
                f"Window {wid} target xi={xi_target:.3f} nm exceeded max_gap_nm={args.max_gap_nm:.3f} nm "
                f"(closest SMD point t={t_seed:.1f} ps, xi={xi_actual:.3f} nm; gap={gap:.3f} nm)"
            )
        if gap > 0.05:
            print(
                f"[WARN] Boundary window {wid} (target={xi_target:.3f} nm) seeded at t={t_seed:.1f} ps "
                f"(xi={xi_actual:.3f} nm, gap={gap:.3f} nm); harmonic restraint will pull in early eq."
            )

        wdir = args.windows_dir / wid
        wdir.mkdir(parents=True, exist_ok=True)
        mdp_out = wdir / "us.mdp"
        mdp_txt = template_txt.replace("__XI_TARGET__", f"{xi_target:.4f}").replace(
            "__K_FORCE__", f"{k_force:.1f}"
        )
        mdp_out.write_text(mdp_txt)

        seed_records.append(
            {
                "win_id": wid,
                "xi_target_nm": f"{xi_target:.3f}",
                "k_kj_mol_nm2": f"{k_force:.1f}",
                "seed_time_ps": f"{t_seed:.1f}",
                "seed_xi_nm": f"{xi_actual:.4f}",
                "seed_d_dbl_nm": f"{d_dbl_actual:.4f}",
                "abs_gap_nm": f"{gap:.4f}",
            }
        )

    args.seed_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.seed_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(seed_records[0].keys()))
        writer.writeheader()
        writer.writerows(seed_records)

    max_obs_gap = max(float(r["abs_gap_nm"]) for r in seed_records)
    print(
        f"Selected {len(seed_records)} SMD seed times (max |xi_seed - xi_target| = {max_obs_gap:.4f} nm) "
        f"and wrote {args.seed_csv}"
    )


if __name__ == "__main__":
    main()
