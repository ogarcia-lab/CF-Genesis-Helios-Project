#!/usr/bin/env python3
"""Run log-space histogram WHAM along xi_core across umbrella windows with block convergence checks.

Pure Python 3 standard library. Reads 02-windows/wXX/us_pullx.xvg, checks adjacent window
histogram overlap, computes the 1D PMF along xi_core = dA - dB with half-block uncertainty,
and reports orthogonal DBLalpha-to-core distance (d_dbl_core) means per window.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from extract_us_windows import parse_pullx_xvg

KB_KJ_MOL_K = 0.00831446261815324


def _logsumexp(vals: list[float]) -> float:
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def solve_wham(
    windows_data: list[tuple[str, float, float, list[float]]],
    bin_centers: list[float],
    bin_width: float,
    temp_k: float,
    tol: float = 1e-8,
    max_iter: int = 5000,
) -> tuple[list[float], list[float], list[int]]:
    """Solve self-consistent WHAM equations in log space.

    Returns (pmf_kj_mol, bin_prob, bin_counts) aligned to `bin_centers`.
    Bins with zero total counts receive math.nan in pmf_kj_mol.
    """
    kbt = KB_KJ_MOL_K * temp_k
    beta = 1.0 / kbt
    n_win = len(windows_data)
    n_bins = len(bin_centers)
    xi_min = bin_centers[0] - 0.5 * bin_width

    counts_per_bin = [0] * n_bins
    n_samples: list[int] = []
    for _, _, _, xs in windows_data:
        n_samples.append(len(xs))
        for x in xs:
            b = int(math.floor((x - xi_min) / bin_width))
            if 0 <= b < n_bins:
                counts_per_bin[b] += 1

    active_bins = [b for b, c in enumerate(counts_per_bin) if c > 0]
    if not active_bins:
        raise SystemExit("No samples fell inside the WHAM bin range")

    log_n = [math.log(n) for n in n_samples]
    log_c = {b: math.log(counts_per_bin[b]) for b in active_bins}
    # Precompute dimensionless bias -beta * 0.5 * k * (x_b - x_i)^2
    bias_mat: list[list[float]] = []
    for _, xi_0, k_val, _ in windows_data:
        row = [-beta * 0.5 * k_val * ((xb - xi_0) ** 2) for xb in bin_centers]
        bias_mat.append(row)

    f_vec = [0.0] * n_win
    log_p = {b: -math.log(len(active_bins)) for b in active_bins}

    for it in range(max_iter):
        for b in active_bins:
            denom = _logsumexp([log_n[i] + f_vec[i] + bias_mat[i][b] for i in range(n_win)])
            log_p[b] = log_c[b] - denom

        # Normalize probabilities over active bins
        norm_p = _logsumexp([log_p[b] for b in active_bins])
        for b in active_bins:
            log_p[b] -= norm_p

        new_f = [0.0] * n_win
        for i in range(n_win):
            new_f[i] = -_logsumexp([log_p[b] + bias_mat[i][b] for b in active_bins])
        shift = new_f[0]
        new_f = [x - shift for x in new_f]

        max_diff = max(abs(a - b) for a, b in zip(new_f, f_vec))
        f_vec = new_f
        if max_diff < tol:
            break

    pmf = [math.nan] * n_bins
    prob = [0.0] * n_bins
    for b in active_bins:
        prob[b] = math.exp(log_p[b])
        pmf[b] = -kbt * log_p[b]

    # Reference zero at minimum PMF in the open basin (xi_core >= 0.25 nm), fallback to global min
    open_vals = [pmf[b] for b in active_bins if bin_centers[b] >= 0.25]
    ref_zero = min(open_vals) if open_vals else min(pmf[b] for b in active_bins)
    for b in active_bins:
        pmf[b] -= ref_zero

    return pmf, prob, counts_per_bin


def _hist_overlap(xs_a: list[float], xs_b: list[float], bin_width: float, xi_lo: float, n_bins: int) -> float:
    ha = [0.0] * n_bins
    hb = [0.0] * n_bins
    for x in xs_a:
        b = int(math.floor((x - xi_lo) / bin_width))
        if 0 <= b < n_bins:
            ha[b] += 1.0
    for x in xs_b:
        b = int(math.floor((x - xi_lo) / bin_width))
        if 0 <= b < n_bins:
            hb[b] += 1.0
    sa = sum(ha) or 1.0
    sb = sum(hb) or 1.0
    return sum(min(a / sa, b / sb) for a, b in zip(ha, hb))


def _mean_sd(vals: list[float]) -> tuple[float, float]:
    m = sum(vals) / len(vals)
    s = math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals))
    return m, s


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--windows_csv", type=Path, required=True)
    ap.add_argument("--windows_dir", type=Path, required=True)
    ap.add_argument("--out_dir", type=Path, required=True)
    ap.add_argument("--discard_ns", type=float, default=2.0)
    ap.add_argument("--bin_width", type=float, default=0.015)
    ap.add_argument("--temp_k", type=float, default=300.0)
    args = ap.parse_args()

    win_rows = list(csv.DictReader(args.windows_csv.open(newline="")))
    discard_ps = args.discard_ns * 1000.0

    full_data: list[tuple[str, float, float, list[float]]] = []
    half1_data: list[tuple[str, float, float, list[float]]] = []
    half2_data: list[tuple[str, float, float, list[float]]] = []
    d_dbl_by_win: dict[str, list[float]] = {}
    all_xi: list[float] = []

    for row in win_rows:
        wid = row["win_id"]
        xi_target = float(row["xi_target_nm"])
        k_val = float(row["k_kj_mol_nm2"])
        pullx_path = args.windows_dir / wid / "us_pullx.xvg"
        if not pullx_path.exists():
            raise SystemExit(f"Missing window pullx output: {pullx_path}")
        trace = [r for r in parse_pullx_xvg(pullx_path) if r[0] >= discard_ps]
        if len(trace) < 10:
            raise SystemExit(f"Too few post-discard samples ({len(trace)}) in {pullx_path}")
        xs = [r[1] for r in trace]
        d_dbls = [r[2] for r in trace]
        mid = len(xs) // 2
        full_data.append((wid, xi_target, k_val, xs))
        half1_data.append((wid, xi_target, k_val, xs[:mid]))
        half2_data.append((wid, xi_target, k_val, xs[mid:]))
        d_dbl_by_win[wid] = d_dbls
        all_xi.extend(xs)

    xi_lo = math.floor(min(all_xi) / args.bin_width) * args.bin_width
    xi_hi = math.ceil(max(all_xi) / args.bin_width) * args.bin_width
    n_bins = max(10, int(round((xi_hi - xi_lo) / args.bin_width)))
    bin_centers = [xi_lo + (b + 0.5) * args.bin_width for b in range(n_bins)]

    pmf_full, prob_full, counts_full = solve_wham(full_data, bin_centers, args.bin_width, args.temp_k)
    pmf_h1, _, _ = solve_wham(half1_data, bin_centers, args.bin_width, args.temp_k)
    pmf_h2, _, _ = solve_wham(half2_data, bin_centers, args.bin_width, args.temp_k)

    # Window diagnostics + neighbor overlaps
    diag_rows: list[dict[str, object]] = []
    for idx, (wid, xi_target, k_val, xs) in enumerate(full_data):
        xm, xs_sd = _mean_sd(xs)
        dm, ds = _mean_sd(d_dbl_by_win[wid])
        ov_next = (
            _hist_overlap(xs, full_data[idx + 1][3], args.bin_width, xi_lo, n_bins)
            if idx + 1 < len(full_data)
            else math.nan
        )
        diag_rows.append(
            {
                "win_id": wid,
                "xi_target_nm": round(xi_target, 3),
                "k_kj_mol_nm2": round(k_val, 1),
                "n_samples": len(xs),
                "xi_mean_nm": round(xm, 4),
                "xi_sd_nm": round(xs_sd, 4),
                "d_dbl_mean_nm": round(dm, 4),
                "d_dbl_sd_nm": round(ds, 4),
                "overlap_with_next": "" if math.isnan(ov_next) else round(ov_next, 3),
            }
        )

    pmf_rows: list[dict[str, object]] = []
    for b, xb in enumerate(bin_centers):
        if counts_full[b] == 0:
            continue
        p_val = pmf_full[b]
        h1_val = pmf_h1[b]
        h2_val = pmf_h2[b]
        err = 0.5 * abs(h1_val - h2_val) if not (math.isnan(h1_val) or math.isnan(h2_val)) else math.nan
        pmf_rows.append(
            {
                "xi_core_nm": round(xb, 4),
                "pmf_kj_mol": round(p_val, 3),
                "block_err_kj_mol": "" if math.isnan(err) else round(err, 3),
                "pmf_half1_kj_mol": "" if math.isnan(h1_val) else round(h1_val, 3),
                "pmf_half2_kj_mol": "" if math.isnan(h2_val) else round(h2_val, 3),
                "count": counts_full[b],
                "prob": f"{prob_full[b]:.6e}",
            }
        )

    kbt = KB_KJ_MOL_K * args.temp_k
    p_open = sum(prob_full[b] for b, xb in enumerate(bin_centers) if xb >= 0.25)
    p_closed = sum(prob_full[b] for b, xb in enumerate(bin_centers) if xb <= -0.35)
    dg_open_to_closed = -kbt * math.log(p_closed / p_open) if (p_open > 0.0 and p_closed > 0.0) else math.nan
    barrier_vals = [pmf_full[b] for b, xb in enumerate(bin_centers) if counts_full[b] > 0 and -0.35 < xb < 0.25]
    max_barrier = max(barrier_vals) if barrier_vals else math.nan
    overlaps = [float(r["overlap_with_next"]) for r in diag_rows[:-1]]
    min_ov = min(overlaps) if overlaps else 0.0

    args.out_dir.mkdir(parents=True, exist_ok=True)
    with (args.out_dir / "pmf_xi_core.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pmf_rows[0].keys()))
        w.writeheader()
        w.writerows(pmf_rows)
    with (args.out_dir / "window_diagnostics.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(diag_rows[0].keys()))
        w.writeheader()
        w.writerows(diag_rows)

    report = [
        "# Apo Open-to-Closed Umbrella Sampling WHAM Summary (v2)",
        "",
        f"- **Windows analyzed:** {len(full_data)} (post-equilibration discard = {args.discard_ns:.1f} ns, T = {args.temp_k:.1f} K)",
        f"- **Minimum adjacent window overlap:** {min_ov:.3f}",
        f"- **Integrated $\\Delta G(\\mathrm{{open}} \\to \\mathrm{{closed}})$:** {dg_open_to_closed:.2f} kJ/mol "
        "(open basin xi_core >= 0.25 nm vs. closed basin xi_core <= -0.35 nm)",
        f"- **Maximum barrier height above open minimum:** {max_barrier:.2f} kJ/mol",
        "",
        "Inspect `window_diagnostics.csv` (`d_dbl_mean_nm`) alongside `pmf_xi_core.csv` to verify whether "
        "the orthogonal NTS-DBLalpha clearance (`d_dbl_core`) relaxed smoothly across intermediate windows "
        "or requires a second umbrella restraint along `d_dbl_core`.",
    ]
    (args.out_dir / "wham_report.md").write_text("\n".join(report) + "\n")
    print(
        f"WHAM complete: dG(open->closed)={dg_open_to_closed:.2f} kJ/mol, "
        f"barrier={max_barrier:.2f} kJ/mol, min_overlap={min_ov:.3f}"
    )


if __name__ == "__main__":
    main()
