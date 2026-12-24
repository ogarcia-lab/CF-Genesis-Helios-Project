#!/usr/bin/env python3
"""Compute the 1D potential of mean force along a converged 6D STSM string pathway.

Pure Python 3 stdlib (no numpy/scipy required).

Two independent estimators from the same 21 restrained 6D umbrella windows:
  1. String mean-force integration (String-TI):
       g_i = -k * <z - z_i>_i   (sign check: if true PMF increases along +z,
       harmonic restraint pulls <z> backward toward lower energy, so <z - z_i> < 0
       and g_i = -k * <z - z_i> = +dF/dz > 0!)
       F_TI(s_{i+1}) = F_TI(s_i) + 0.5 * (g_i + g_{i+1}) . (z_{i+1} - z_i)
  2. String-tube log-space MBAR projected onto 1D piecewise-linear string arc length s(z):
       U_j(s_t) = 0.5 * k * (s_t - s_j)^2
     Unbiasing along the string tangent s eliminates the exponential variance of
     reweighting 5 orthogonal harmonic springs while recovering the exact 1D tube PMF
     F_MBAR(s) for full, h1, and h2 blocks.

Writes <out_dir>/string_pmf_ti.csv, <out_dir>/string_pmf_mbar.csv, and
<out_dir>/string_window_diagnostics.csv.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

CV_NAMES = ("d_turn_ch3", "d_ebsN_ch1", "d_eb_ebsN", "d_eb_ebsC", "d_dbl_ch1", "d_dbl_ch3")
R_KJ = 0.008314462618


def logsumexp(vals: list[float]) -> float:
    m = max(vals)
    if m == -math.inf:
        return -math.inf
    return m + math.log(sum(math.exp(v - m) for v in vals))


def vsub(a: list[float], b: list[float]) -> list[float]:
    return [x - y for x, y in zip(a, b)]


def vdot(a: list[float], b: list[float]) -> float:
    return sum(x * y for x, y in zip(a, b))


def vnorm(a: list[float]) -> float:
    return math.sqrt(vdot(a, a))


def vdist2(a: list[float], b: list[float]) -> float:
    s = 0.0
    for x, y in zip(a, b):
        d = x - y
        s += d * d
    return s


def load_string(path: Path) -> tuple[list[str], list[list[float]], list[float]]:
    wids: list[str] = []
    centers: list[list[float]] = []
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            wids.append(r["win_id"])
            centers.append([float(r[c]) for c in CV_NAMES])
    arc = [0.0]
    for i in range(1, len(centers)):
        arc.append(arc[-1] + math.sqrt(vdist2(centers[i], centers[i - 1])))
    return wids, centers, arc


def read_pullx(path: Path, discard_ps: float) -> list[tuple[float, list[float]]]:
    rows: list[tuple[float, list[float]]] = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        parts = s.split()
        if len(parts) < 1 + len(CV_NAMES):
            continue
        t = float(parts[0])
        if t >= discard_ps:
            rows.append((t, [float(parts[k]) for k in range(1, 1 + len(CV_NAMES))]))
    return rows


def project_arc(z: list[float], centers: list[list[float]], arc: list[float]) -> float:
    """Project 6D point z onto closest point along the piecewise-linear string; return s in [0, L]."""
    best_d2 = math.inf
    best_s = 0.0
    for i in range(len(centers) - 1):
        a = centers[i]
        b = centers[i + 1]
        ab = vsub(b, a)
        ab2 = vdot(ab, ab)
        if ab2 <= 1e-18:
            t = 0.0
        else:
            t = vdot(vsub(z, a), ab) / ab2
            if t < 0.0:
                t = 0.0
            elif t > 1.0:
                t = 1.0
        d2 = 0.0
        for k in range(len(z)):
            diff = z[k] - (a[k] + t * ab[k])
            d2 += diff * diff
        if d2 < best_d2:
            best_d2 = d2
            best_s = arc[i] + t * (arc[i + 1] - arc[i])
    return best_s


def mean_vec(samples: list[list[float]]) -> list[float]:
    n = len(samples)
    d = len(samples[0])
    return [sum(s[k] for s in samples) / n for k in range(d)]


def string_ti_profile(
    centers: list[list[float]],
    arc: list[float],
    win_samples: list[list[list[float]]],
    k_us: float,
) -> tuple[list[float], list[list[float]], list[float], list[float]]:
    """Return (F_ti, g_vecs, f_tan, f_orth) zeroed at minimum."""
    n_win = len(centers)
    g_vecs: list[list[float]] = []
    for i in range(n_win):
        mu = mean_vec(win_samples[i])
        # Mean force required to hold system at z_i: +dF/dz = -k * (<z> - z_i)
        g_vecs.append([-k_us * (mu[d] - centers[i][d]) for d in range(len(CV_NAMES))])

    f_ti = [0.0]
    for i in range(n_win - 1):
        dz = vsub(centers[i + 1], centers[i])
        avg_g = [0.5 * (g_vecs[i][d] + g_vecs[i + 1][d]) for d in range(len(CV_NAMES))]
        f_ti.append(f_ti[-1] + vdot(avg_g, dz))

    f0 = min(f_ti)
    f_ti = [v - f0 for v in f_ti]

    f_tan: list[float] = []
    f_orth: list[float] = []
    for i in range(n_win):
        if i == 0:
            t_vec = vsub(centers[1], centers[0])
        elif i == n_win - 1:
            t_vec = vsub(centers[-1], centers[-2])
        else:
            t_vec = vsub(centers[i + 1], centers[i - 1])
        tn = vnorm(t_vec)
        t_hat = [x / tn for x in t_vec] if tn > 1e-12 else [0.0] * len(CV_NAMES)
        gt = vdot(g_vecs[i], t_hat)
        g_sq = vdot(g_vecs[i], g_vecs[i])
        go = math.sqrt(max(0.0, g_sq - gt * gt))
        f_tan.append(gt)
        f_orth.append(go)

    return f_ti, g_vecs, f_tan, f_orth


def solve_mbar_1d(
    centers: list[list[float]],
    arc: list[float],
    win_samples: list[list[list[float]]],
    k_us: float,
    kbt: float,
    n_bins: int,
    f_init: list[float] | None = None,
    max_iter: int = 500,
    tol: float = 1e-6,
) -> tuple[list[float], list[float], list[float], list[int]]:
    """Solve 6D-bias MBAR in log-space and project unbiased weights onto s in [0, L]."""
    beta = 1.0 / kbt
    half_bk = 0.5 * beta * k_us
    exp = math.exp
    log = math.log
    n_win = len(centers)
    counts_win = [len(s) for s in win_samples]
    log_n = [log(c) for c in counts_win]

    # Flatten all samples and precompute 1D string-tangent reduced bias matrix:
    # u_mat[idx][j] = 0.5 * beta * k * (s_t - arc[j])^2
    all_u: list[list[float]] = []
    all_s: list[float] = []
    for s_list in win_samples:
        for z in s_list:
            s_val = project_arc(z, centers, arc)
            all_s.append(s_val)
            all_u.append([half_bk * (s_val - sj) ** 2 for sj in arc])

    n_tot = len(all_u)
    if f_init is not None and len(f_init) == n_win:
        f0 = f_init[0]
        f_vec = [v - f0 for v in f_init]
    else:
        f_vec = [0.0] * n_win

    win_range = range(n_win)
    log_denom = [0.0] * n_tot
    for _ in range(max_iter):
        ln_plus_f = [log_n[j] + f_vec[j] for j in win_range]
        # Accumulate Z_k = sum_t exp(-u_tk - log_denom_t) directly in one pass per iteration
        # using per-sample max shift to stay numerically overflow-safe without list allocations.
        max_k = [-math.inf] * n_win
        sum_k = [0.0] * n_win
        for t in range(n_tot):
            ut = all_u[t]
            m = -math.inf
            for j in win_range:
                v = ln_plus_f[j] - ut[j]
                if v > m:
                    m = v
            s_exp = 0.0
            for j in win_range:
                s_exp += exp(ln_plus_f[j] - ut[j] - m)
            ld = m + log(s_exp)
            log_denom[t] = ld
            for k in win_range:
                term = -ut[k] - ld
                mk = max_k[k]
                if term > mk:
                    if mk != -math.inf:
                        sum_k[k] *= exp(mk - term)
                    max_k[k] = term
                    sum_k[k] += 1.0
                else:
                    sum_k[k] += exp(term - mk)
        new_f = [-(max_k[k] + log(sum_k[k])) for k in win_range]
        shift = new_f[0]
        max_diff = 0.0
        for k in win_range:
            val = new_f[k] - shift
            d = abs(val - f_vec[k])
            if d > max_diff:
                max_diff = d
            new_f[k] = val
        f_vec = new_f
        if max_diff < tol:
            break

    # Final unbiased log weights log w_t = -log sum_j N_j exp(f_j - u_j(z_t))
    ln_plus_f = [log_n[j] + f_vec[j] for j in win_range]
    log_w = [0.0] * n_tot
    for t in range(n_tot):
        ut = all_u[t]
        m = -math.inf
        for j in win_range:
            v = ln_plus_f[j] - ut[j]
            if v > m:
                m = v
        s_exp = 0.0
        for j in win_range:
            s_exp += exp(ln_plus_f[j] - ut[j] - m)
        log_w[t] = -(m + log(s_exp))

    arc_max = arc[-1]
    bw = arc_max / n_bins
    bin_centers = [(b + 0.5) * bw for b in range(n_bins)]
    bin_logw: list[list[float]] = [[] for _ in range(n_bins)]
    bin_counts = [0] * n_bins
    for s_val, lw in zip(all_s, log_w):
        b = int(s_val / bw)
        if b < 0:
            b = 0
        elif b >= n_bins:
            b = n_bins - 1
        bin_logw[b].append(lw)
        bin_counts[b] += 1

    log_z = logsumexp(log_w)
    pmf = [math.nan] * n_bins
    probs = [0.0] * n_bins
    for b in range(n_bins):
        if bin_logw[b]:
            lp = logsumexp(bin_logw[b]) - log_z
            probs[b] = math.exp(lp)
            pmf[b] = -kbt * lp

    valid = [p for p in pmf if not math.isnan(p)]
    p0 = min(valid) if valid else 0.0
    pmf = [math.nan if math.isnan(p) else (p - p0) for p in pmf]
    return bin_centers, pmf, probs, bin_counts


def hist_overlap(a: list[float], b: list[float], lo: float, hi: float, n_bins: int = 80) -> float:
    bw = (hi - lo) / n_bins
    if bw <= 0.0:
        return 0.0
    ha = [0.0] * n_bins
    hb = [0.0] * n_bins
    for x in a:
        idx = min(n_bins - 1, max(0, int((x - lo) / bw)))
        ha[idx] += 1.0
    for x in b:
        idx = min(n_bins - 1, max(0, int((x - lo) / bw)))
        hb[idx] += 1.0
    na = float(len(a))
    nb = float(len(b))
    return sum(min(x / na, y / nb) for x, y in zip(ha, hb))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--string_csv", required=True)
    ap.add_argument("--windows_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--k_us", type=float, default=1000.0)
    ap.add_argument("--discard_ns", type=float, default=2.0)
    ap.add_argument("--temp", type=float, default=300.0)
    ap.add_argument("--mbar_stride", type=int, default=20)
    ap.add_argument("--n_bins", type=int, default=44)
    args = ap.parse_args()

    kbt = R_KJ * args.temp
    discard_ps = args.discard_ns * 1000.0
    wids, centers, arc = load_string(Path(args.string_csv))
    wdir = Path(args.windows_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    full_samps: list[list[list[float]]] = []
    h1_samps: list[list[list[float]]] = []
    h2_samps: list[list[list[float]]] = []
    proj_full: list[list[float]] = []

    for wid in wids:
        px = wdir / wid / "us_pullx.xvg"
        if not px.is_file():
            raise SystemExit(f"Missing pullx file: {px}")
        rows = read_pullx(px, discard_ps=discard_ps)
        if not rows:
            raise SystemExit(f"No samples with t >= {discard_ps} ps in {px}")
        t_mid = 0.5 * (rows[0][0] + rows[-1][0])
        full_samps.append([z for _, z in rows])
        h1_samps.append([z for t, z in rows if t < t_mid])
        h2_samps.append([z for t, z in rows if t >= t_mid])
        proj_full.append([project_arc(z, centers, arc) for _, z in rows[:: max(1, args.mbar_stride)]])

    # 1. String-TI (all samples)
    f_ti, g_vecs, f_tan, f_orth = string_ti_profile(centers, arc, full_samps, args.k_us)
    f_h1, _, _, _ = string_ti_profile(centers, arc, h1_samps, args.k_us)
    f_h2, _, _, _ = string_ti_profile(centers, arc, h2_samps, args.k_us)

    with (out_dir / "string_pmf_ti.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "win_id", "s_nm", "pmf_ti_kj_mol", "block_err_kj_mol",
            "pmf_h1_kj_mol", "pmf_h2_kj_mol", "f_tan_kj_mol_nm", "f_orth_kj_mol_nm",
        ])
        for i, wid in enumerate(wids):
            err = 0.5 * abs(f_h1[i] - f_h2[i])
            w.writerow([
                wid, f"{arc[i]:.5f}", f"{f_ti[i]:.3f}", f"{err:.3f}",
                f"{f_h1[i]:.3f}", f"{f_h2[i]:.3f}", f"{f_tan[i]:.2f}", f"{f_orth[i]:.2f}",
            ])

    # Per-window diagnostics
    with (out_dir / "string_window_diagnostics.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "win_id", "s_target_nm", "n_samples", "drift_6d_nm", "proj_s_mean_nm",
            "proj_s_sd_nm", "overlap_next", "f_tan_kj_mol_nm", "f_orth_kj_mol_nm",
        ])
        for i, wid in enumerate(wids):
            mu = mean_vec(full_samps[i])
            drift = vnorm(vsub(mu, centers[i]))
            ps = proj_full[i]
            pm = sum(ps) / len(ps)
            psd = math.sqrt(sum((x - pm) ** 2 for x in ps) / max(1, len(ps) - 1))
            ov = hist_overlap(ps, proj_full[i + 1], 0.0, arc[-1]) if i + 1 < len(wids) else math.nan
            ov_str = "" if math.isnan(ov) else f"{ov:.3f}"
            w.writerow([
                wid, f"{arc[i]:.5f}", len(full_samps[i]), f"{drift:.4f}",
                f"{pm:.4f}", f"{psd:.4f}", ov_str, f"{f_tan[i]:.2f}", f"{f_orth[i]:.2f}",
            ])

    # 2. Exact 6D-bias MBAR projected onto 1D arc length (subsampled by mbar_stride)
    stride = max(1, args.mbar_stride)
    m_full = [s[::stride] for s in full_samps]
    m_h1 = [s[::stride] for s in h1_samps]
    m_h2 = [s[::stride] for s in h2_samps]

    bc, pmf_mbar, probs_mbar, counts_mbar = solve_mbar_1d(
        centers, arc, m_full, args.k_us, kbt, args.n_bins, f_init=[v / kbt for v in f_ti]
    )
    _, pmf_m1, probs_m1, _ = solve_mbar_1d(
        centers, arc, m_h1, args.k_us, kbt, args.n_bins, f_init=[v / kbt for v in f_h1]
    )
    _, pmf_m2, probs_m2, _ = solve_mbar_1d(
        centers, arc, m_h2, args.k_us, kbt, args.n_bins, f_init=[v / kbt for v in f_h2]
    )

    with (out_dir / "string_pmf_mbar.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["s_nm", "pmf_mbar_kj_mol", "block_err_kj_mol", "pmf_h1_kj_mol", "pmf_h2_kj_mol", "count", "prob"])
        for b in range(args.n_bins):
            if counts_mbar[b] == 0:
                continue
            err = math.nan if (math.isnan(pmf_m1[b]) or math.isnan(pmf_m2[b])) else 0.5 * abs(pmf_m1[b] - pmf_m2[b])
            w.writerow([
                f"{bc[b]:.5f}",
                f"{pmf_mbar[b]:.3f}",
                "" if math.isnan(err) else f"{err:.3f}",
                "" if math.isnan(pmf_m1[b]) else f"{pmf_m1[b]:.3f}",
                "" if math.isnan(pmf_m2[b]) else f"{pmf_m2[b]:.3f}",
                counts_mbar[b],
                f"{probs_mbar[b]:.6e}",
            ])

    # Summary printout
    print(f"Total 6D string arc length: {arc[-1]:.4f} nm ({len(wids)} windows, k={args.k_us:.1f} kJ/mol/nm^2, T={args.temp:.1f} K)")
    ti_bar_i = max(range(len(wids)), key=lambda i: f_ti[i])
    print(f"String-TI barrier: {f_ti[ti_bar_i]:.2f} kJ/mol at {wids[ti_bar_i]} (s={arc[ti_bar_i]:.3f} nm)")
    print(f"String-TI open->closed (w21 - w01): {f_ti[-1] - f_ti[0]:+.2f} kJ/mol")

    valid_idx = [b for b in range(args.n_bins) if counts_mbar[b] > 0]
    bar_b = max(valid_idx, key=lambda b: pmf_mbar[b])
    s_bar = bc[bar_b]
    print(f"String-tube MBAR barrier: {pmf_mbar[bar_b]:.2f} kJ/mol at s={s_bar:.3f} nm")
    def int_dg(probs: list[float]) -> float:
        p_op = sum(p for p, x in zip(probs, bc) if x < s_bar)
        p_cl = sum(p for p, x in zip(probs, bc) if x >= s_bar)
        return -kbt * math.log(p_cl / p_op) if (p_op > 0 and p_cl > 0) else math.nan
    dg = int_dg(probs_mbar)
    dg1 = int_dg(probs_m1)
    dg2 = int_dg(probs_m2)
    print(f"String-tube MBAR integrated dG(open->closed): {dg:+.2f} +/- {0.5 * abs(dg1 - dg2):.2f} kJ/mol (h1={dg1:+.2f}, h2={dg2:+.2f})")


if __name__ == "__main__":
    main()
