#!/usr/bin/env python3
"""Analyze single-site RBFE equilibrium windows via gmx bar summary and TI dhdl.xvg integration.

Pure Python 3 stdlib (no numpy/scipy required).

For each mutation and leg found under --root (default: pfemp1/md/FEP/single_site_rbfe/runs):
  - Parses bar_summary.txt for the total gmx bar dG +/- error (kJ/mol)
  - Parses lam00..lam15/dhdl.xvg (t >= --discard_ps) for dH/dlambda mean and SEM per window
  - Computes trapezoidal TI dG over full, first half, and second half of the production window
  - Closes the thermodynamic cycle: ddG_bind = dG_complex - dG_free (kJ/mol and kcal/mol)

Writes <out_dir>/rbfe_summary.csv and <out_dir>/rbfe_report.md.
"""

import argparse
import csv
import glob
import math
import os
import re
import sys

KCAL_IN_KJ = 4.184
DEFAULT_LAMBDAS = [
    0.00, 0.05, 0.10, 0.16, 0.23, 0.30, 0.38, 0.46,
    0.54, 0.62, 0.70, 0.77, 0.84, 0.90, 0.95, 1.00,
]
LAMBDAS_18W = [
    0.00, 0.02, 0.05, 0.10, 0.16, 0.23, 0.30, 0.38, 0.46,
    0.54, 0.62, 0.70, 0.77, 0.84, 0.90, 0.95, 0.98, 1.00,
]


def detect_lambdas(leg_dir):
    if os.path.isfile(os.path.join(leg_dir, "lam17", "dhdl.xvg")):
        return LAMBDAS_18W
    return DEFAULT_LAMBDAS


def parse_bar_summary(path):
    """Return (dg_kj, err_kj) from gmx bar stdout saved in bar_summary.txt, or (None, None)."""
    if not os.path.isfile(path):
        return None, None
    total_re = re.compile(
        r"total\s+[\d.]+\s*-\s*[\d.]+[\s,]+DG\s*=?\s*([+-]?\d+(?:\.\d+)?)\s+\+/-\s+([+-]?\d+(?:\.\d+)?)",
        re.IGNORECASE,
    )
    dg, err = None, None
    with open(path, "r") as fh:
        for line in fh:
            m = total_re.search(line)
            if m:
                dg = float(m.group(1))
                err = float(m.group(2))
    return dg, err


def parse_dhdl_xvg(path, discard_ps=1000.0):
    """Return (times_ps, dhdl_vals) for t >= discard_ps from a GROMACS dhdl.xvg file.

    Handles both single-column (t, dH/dl) and multi-column (t, total E, dH/dl, ...) layouts by
    inspecting @ sN legend labels.
    """
    if not os.path.isfile(path):
        return [], []
    dhdl_col = None
    legends = {}
    times = []
    vals = []
    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("@"):
                m = re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"', s)
                if m:
                    legends[int(m.group(1))] = m.group(2)
                continue
            parts = s.split()
            if dhdl_col is None:
                # Find column matching dH/dlambda legend; s0 maps to parts[1]
                for idx, leg in legends.items():
                    low = leg.lower()
                    if "dh/d" in low or "d\\sh\\n/d" in low or "dh/dl" in low or "fep" in low:
                        if "delta" not in low and "d" in low and "/" in low:
                            dhdl_col = idx + 1
                            break
                if dhdl_col is None:
                    # Fallback: if 2 cols -> col 1; if >2 cols and legends mention "Total Energy" -> col 2
                    if len(parts) >= 3 and legends.get(0, "").lower().startswith("total energy"):
                        dhdl_col = 2
                    else:
                        dhdl_col = 1
            if dhdl_col >= len(parts):
                continue
            t = float(parts[0])
            if t >= discard_ps:
                times.append(t)
                vals.append(float(parts[dhdl_col]))
    return times, vals


def mean_sem(xs):
    n = len(xs)
    if n == 0:
        return None, None
    mu = sum(xs) / n
    if n == 1:
        return mu, 0.0
    var = sum((x - mu) ** 2 for x in xs) / (n - 1)
    # Naive sample SEM (report clearly; autocorrelation can inflate effective error)
    return mu, math.sqrt(var / n)


def trapz_ti(lambdas, means, sems):
    dg = 0.0
    var = 0.0
    for i in range(len(lambdas) - 1):
        dl = lambdas[i + 1] - lambdas[i]
        dg += 0.5 * dl * (means[i] + means[i + 1])
        var += (0.5 * dl * sems[i]) ** 2 + (0.5 * dl * sems[i + 1]) ** 2
    return dg, math.sqrt(var)


def analyze_leg(leg_dir, lambdas, discard_ps):
    bar_dg, bar_err = parse_bar_summary(os.path.join(leg_dir, "bar_summary.txt"))
    means_full, sems_full = [], []
    means_h1, sems_h1 = [], []
    means_h2, sems_h2 = [], []
    missing = []
    n_samples = []

    for i in range(len(lambdas)):
        p = os.path.join(leg_dir, f"lam{i:02d}", "dhdl.xvg")
        times, vals = parse_dhdl_xvg(p, discard_ps=discard_ps)
        if not vals:
            missing.append(f"lam{i:02d}")
            continue
        n_samples.append(len(vals))
        m_f, s_f = mean_sem(vals)
        means_full.append(m_f)
        sems_full.append(s_f)

        t_mid = 0.5 * (times[0] + times[-1])
        v1 = [v for t, v in zip(times, vals) if t < t_mid]
        v2 = [v for t, v in zip(times, vals) if t >= t_mid]
        m1, s1 = mean_sem(v1 if v1 else vals)
        m2, s2 = mean_sem(v2 if v2 else vals)
        means_h1.append(m1); sems_h1.append(s1)
        means_h2.append(m2); sems_h2.append(s2)

    res = {
        "n_windows": len(lambdas) - len(missing),
        "n_expected": len(lambdas),
        "missing": ",".join(missing),
        "min_samples": min(n_samples) if n_samples else 0,
        "bar_dg_kj": bar_dg,
        "bar_err_kj": bar_err,
        "ti_dg_kj": None,
        "ti_err_kj": None,
        "ti_h1_kj": None,
        "ti_h2_kj": None,
        "ti_drift_kj": None,
        "bar_minus_ti_kj": None,
        "per_window": [],
    }
    if not missing:
        ti_dg, ti_err = trapz_ti(lambdas, means_full, sems_full)
        h1_dg, _ = trapz_ti(lambdas, means_h1, sems_h1)
        h2_dg, _ = trapz_ti(lambdas, means_h2, sems_h2)
        res["ti_dg_kj"] = ti_dg
        res["ti_err_kj"] = ti_err
        res["ti_h1_kj"] = h1_dg
        res["ti_h2_kj"] = h2_dg
        res["ti_drift_kj"] = h2_dg - h1_dg
        if bar_dg is not None:
            res["bar_minus_ti_kj"] = bar_dg - ti_dg
        for i, lam in enumerate(lambdas):
            res["per_window"].append((i, lam, means_full[i], sems_full[i], means_h1[i], means_h2[i]))
    return res


def fmt(val, nd=2):
    return "NA" if val is None else f"{val:+.{nd}f}"


def fmt_u(val, nd=2):
    return "NA" if val is None else f"{val:.{nd}f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", default="pfemp1/md/FEP/single_site_rbfe/runs")
    ap.add_argument("--mutations_csv", default="pfemp1/md/FEP/single_site_rbfe/inputs/mutations.csv")
    ap.add_argument("--out_dir", default="")
    ap.add_argument("--discard_ps", type=float, default=1000.0)
    args = ap.parse_args()

    out_dir = args.out_dir if args.out_dir else os.path.join(args.root, "summary")
    os.makedirs(out_dir, exist_ok=True)

    # Determine mutation order and metadata from CSV if available, else directory scan
    meta = {}
    mut_ids = []
    if os.path.isfile(args.mutations_csv):
        with open(args.mutations_csv, newline="") as fh:
            for r in csv.DictReader(fh):
                mid = r["mut_id"]
                if mid not in meta:
                    meta[mid] = (r.get("role", ""), r.get("hypothesis", ""))
                    mut_ids.append(mid)
    if not mut_ids and os.path.isdir(args.root):
        for p in sorted(glob.glob(os.path.join(args.root, "*"))):
            if os.path.isdir(p) and os.path.basename(p) != "summary":
                mut_ids.append(os.path.basename(p))
                meta[os.path.basename(p)] = ("", "")

    rows = []
    md_lines = [
        "# Single-Site RBFE Summary (`DP4_14464`)",
        "",
        f"Thermodynamic cycle: $\\Delta\\Delta G_{{\\mathrm{{bind}}}} = \\Delta G_{{\\mathrm{{complex}}}}(\\mathrm{{WT}} \\to \\mathrm{{mut}}) - \\Delta G_{{\\mathrm{{free}}}}(\\mathrm{{WT}} \\to \\mathrm{{mut}})$. Negative values predict tighter binding. Discard window: `t < {args.discard_ps:.0f} ps`. Conversion: `1 kcal/mol = 4.184 kJ/mol`.",
        "",
        "| Mutation | Role | Leg windows (F/C) | BAR `dG_free` (kJ/mol) | BAR `dG_complex` (kJ/mol) | BAR `ddG_bind` (kJ/mol) | BAR `ddG_bind` (kcal/mol) | TI `ddG_bind` (kcal/mol) | Block drift F/C (kJ/mol) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]

    for mid in mut_ids:
        role, hyp = meta.get(mid, ("", ""))
        free_dir = os.path.join(args.root, mid, "free")
        comp_dir = os.path.join(args.root, mid, "complex")
        free = analyze_leg(free_dir, detect_lambdas(free_dir), args.discard_ps)
        comp = analyze_leg(comp_dir, detect_lambdas(comp_dir), args.discard_ps)

        bar_ddg_kj = bar_ddg_err_kj = None
        if free["bar_dg_kj"] is not None and comp["bar_dg_kj"] is not None:
            bar_ddg_kj = comp["bar_dg_kj"] - free["bar_dg_kj"]
            bar_ddg_err_kj = math.sqrt((comp["bar_err_kj"] or 0.0) ** 2 + (free["bar_err_kj"] or 0.0) ** 2)

        ti_ddg_kj = ti_ddg_err_kj = None
        if free["ti_dg_kj"] is not None and comp["ti_dg_kj"] is not None:
            ti_ddg_kj = comp["ti_dg_kj"] - free["ti_dg_kj"]
            ti_ddg_err_kj = math.sqrt((comp["ti_err_kj"] or 0.0) ** 2 + (free["ti_err_kj"] or 0.0) ** 2)

        bar_ddg_kcal = None if bar_ddg_kj is None else bar_ddg_kj / KCAL_IN_KJ
        bar_ddg_err_kcal = None if bar_ddg_err_kj is None else bar_ddg_err_kj / KCAL_IN_KJ
        ti_ddg_kcal = None if ti_ddg_kj is None else ti_ddg_kj / KCAL_IN_KJ
        ti_ddg_err_kcal = None if ti_ddg_err_kj is None else ti_ddg_err_kj / KCAL_IN_KJ

        rows.append({
            "mut_id": mid,
            "role": role,
            "free_windows": free["n_windows"],
            "complex_windows": comp["n_windows"],
            "free_bar_dg_kj": "" if free["bar_dg_kj"] is None else f"{free['bar_dg_kj']:.4f}",
            "free_bar_err_kj": "" if free["bar_err_kj"] is None else f"{free['bar_err_kj']:.4f}",
            "complex_bar_dg_kj": "" if comp["bar_dg_kj"] is None else f"{comp['bar_dg_kj']:.4f}",
            "complex_bar_err_kj": "" if comp["bar_err_kj"] is None else f"{comp['bar_err_kj']:.4f}",
            "bar_ddg_kj": "" if bar_ddg_kj is None else f"{bar_ddg_kj:.4f}",
            "bar_ddg_err_kj": "" if bar_ddg_err_kj is None else f"{bar_ddg_err_kj:.4f}",
            "bar_ddg_kcal": "" if bar_ddg_kcal is None else f"{bar_ddg_kcal:.4f}",
            "bar_ddg_err_kcal": "" if bar_ddg_err_kcal is None else f"{bar_ddg_err_kcal:.4f}",
            "free_ti_dg_kj": "" if free["ti_dg_kj"] is None else f"{free['ti_dg_kj']:.4f}",
            "free_ti_h1_kj": "" if free["ti_h1_kj"] is None else f"{free['ti_h1_kj']:.4f}",
            "free_ti_h2_kj": "" if free["ti_h2_kj"] is None else f"{free['ti_h2_kj']:.4f}",
            "complex_ti_dg_kj": "" if comp["ti_dg_kj"] is None else f"{comp['ti_dg_kj']:.4f}",
            "complex_ti_h1_kj": "" if comp["ti_h1_kj"] is None else f"{comp['ti_h1_kj']:.4f}",
            "complex_ti_h2_kj": "" if comp["ti_h2_kj"] is None else f"{comp['ti_h2_kj']:.4f}",
            "ti_ddg_kj": "" if ti_ddg_kj is None else f"{ti_ddg_kj:.4f}",
            "ti_ddg_err_kj": "" if ti_ddg_err_kj is None else f"{ti_ddg_err_kj:.4f}",
            "ti_ddg_kcal": "" if ti_ddg_kcal is None else f"{ti_ddg_kcal:.4f}",
            "ti_ddg_err_kcal": "" if ti_ddg_err_kcal is None else f"{ti_ddg_err_kcal:.4f}",
            "free_bar_minus_ti_kj": "" if free["bar_minus_ti_kj"] is None else f"{free['bar_minus_ti_kj']:.4f}",
            "complex_bar_minus_ti_kj": "" if comp["bar_minus_ti_kj"] is None else f"{comp['bar_minus_ti_kj']:.4f}",
        })

        md_lines.append(
            f"| `{mid}` | `{role}` | {free['n_windows']}/{comp['n_windows']} "
            f"| {fmt(free['bar_dg_kj'])} +/- {fmt_u(free['bar_err_kj'])} "
            f"| {fmt(comp['bar_dg_kj'])} +/- {fmt_u(comp['bar_err_kj'])} "
            f"| {fmt(bar_ddg_kj)} +/- {fmt_u(bar_ddg_err_kj)} "
            f"| {fmt(bar_ddg_kcal)} +/- {fmt_u(bar_ddg_err_kcal)} "
            f"| {fmt(ti_ddg_kcal)} +/- {fmt_u(ti_ddg_err_kcal)} "
            f"| {fmt(free['ti_drift_kj'])} / {fmt(comp['ti_drift_kj'])} |"
        )

    csv_path = os.path.join(out_dir, "rbfe_summary.csv")
    if rows:
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    md_lines.extend([
        "",
        "## Per-Leg BAR vs. TI Consistency",
        "",
        "| Mutation | Leg | `bar - ti` (kJ/mol) | TI h1 (kJ/mol) | TI h2 (kJ/mol) | Missing windows |",
        "|---|---|---:|---:|---:|---|",
    ])
    for mid in mut_ids:
        for leg_name in ("free", "complex"):
            ldir = os.path.join(args.root, mid, leg_name)
            leg = analyze_leg(ldir, detect_lambdas(ldir), args.discard_ps)
            md_lines.append(
                f"| `{mid}` | `{leg_name}` | {fmt(leg['bar_minus_ti_kj'])} "
                f"| {fmt(leg['ti_h1_kj'])} | {fmt(leg['ti_h2_kj'])} | {leg['missing'] or 'none'} |"
            )

    md_path = os.path.join(out_dir, "rbfe_report.md")
    with open(md_path, "w") as fh:
        fh.write("\n".join(md_lines) + "\n")

    print(f"Wrote {csv_path}")
    print(f"Wrote {md_path}")
    print("\n".join(md_lines))


if __name__ == "__main__":
    main()
