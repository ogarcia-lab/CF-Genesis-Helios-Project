#!/usr/bin/env python3
"""Compute 4D pocket-only String-TI and String-tube MBAR PMFs for holo (and optional apo) US.

Pure Python 3 stdlib (no numpy/scipy required).

Uses the 4 restrained pocket CVs along inputs/string_iter_16.csv:
  1. d_turn_ch3  = COM(A 659-664) -- COM(A 702-709)
  2. d_ebsN_ch1  = COM(A 665-670) -- COM(A 573-580)
  3. d_eb_ebsN   = COM(A 652-657) -- COM(A 665-670)
  4. d_eb_ebsC   = COM(A 652-657) -- COM(A 672-677)

In holo pullx files, columns 5..8 are passive k=0.0 monitors:
  5. d_dbl_ch1     = COM(A 320-365) -- COM(A 573-580)
  6. d_dbl_ch3     = COM(A 320-365) -- COM(A 702-709)
  7. d_binder_eb   = COM(B 1-103)   -- COM(A 652-657)
  8. d_binder_dbl  = COM(B 1-103)   -- COM(A 320-365)

Both holo and optional --apo_windows_dir are projected onto the exact same 4D pocket arc
length s_4 so the two PMFs compare directly apples-to-apples.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

POCKET_CVS = ("d_turn_ch3", "d_ebsN_ch1", "d_eb_ebsN", "d_eb_ebsC")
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


def mean_std_min(vals: list[float]) -> tuple[float, float, float]:
    n = len(vals)
    mu = sum(vals) / n
    sd = math.sqrt(sum((x - mu) ** 2 for x in vals) / max(1, n - 1))
    return mu, sd, min(vals)


def load_pocket_string(path: Path) -> tuple[list[str], list[list[float]], list[float]]:
    wids: list[str] = []
    centers: list[list[float]] = []
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            wids.append(r["win_id"])
            centers.append([float(r[c]) for c in POCKET_CVS])
    arc = [0.0]
    for i in range(1, len(centers)):
        arc.append(arc[-1] + math.sqrt(vdist2(centers[i], centers[i - 1])))
    return wids, centers, arc


def read_pullx(
    path: Path, discard_ps: float, expect_passive: bool
) -> list[tuple[float, list[float], list[float]]]:
    min_cols = 1 + (8 if expect_passive else 4)
    rows: list[tuple[float, list[float], list[float]]] = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        parts = s.split()
        if len(parts) < min_cols:
            continue
        t = float(parts[0])
        if t < discard_ps:
            continue
        pocket = [float(parts[k]) for k in range(1, 5)]
        passive = [float(parts[k]) for k in range(5, 9)] if (expect_passive and len(parts) >= 9) else []
        rows.append((t, pocket, passive))
    return rows


def project_arc(z: list[float], centers: list[list[float]], arc: list[float]) -> float:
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
    win_samples: list[list[list[float]]],
    k_us: float,
) -> tuple[list[float], list[float], list[float]]:
    n_win = len(centers)
    n_dim = len(POCKET_CVS)
    g_vecs: list[list[float]] = []
    for i in range(n_win):
        mu = mean_vec(win_samples[i])
        g_vecs.append([-k_us * (mu[d] - centers[i][d]) for d in range(n_dim)])

    f_ti = [0.0]
    for i in range(n_win - 1):
        dz = vsub(centers[i + 1], centers[i])
        avg_g = [0.5 * (g_vecs[i][d] + g_vecs[i + 1][d]) for d in range(n_dim)]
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
        t_hat = [x / tn for x in t_vec] if tn > 1e-12 else [0.0] * n_dim
        gt = vdot(g_vecs[i], t_hat)
        g_sq = vdot(g_vecs[i], g_vecs[i])
        f_tan.append(gt)
        f_orth.append(math.sqrt(max(0.0, g_sq - gt * gt)))
    return f_ti, f_tan, f_orth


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
    beta = 1.0 / kbt
    half_bk = 0.5 * beta * k_us
    exp = math.exp
    log = math.log
    n_win = len(centers)
    log_n = [log(len(s)) for s in win_samples]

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
    for _ in range(max_iter):
        ln_plus_f = [log_n[j] + f_vec[j] for j in win_range]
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

    arc_lo, arc_hi = arc[0], arc[-1]
    bw = (arc_hi - arc_lo) / n_bins
    bin_centers = [arc_lo + (b + 0.5) * bw for b in range(n_bins)]
    bin_logw: list[list[float]] = [[] for _ in range(n_bins)]
    bin_counts = [0] * n_bins
    for s_val, lw in zip(all_s, log_w):
        b = int((s_val - arc_lo) / bw)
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


def analyze_dataset(
    label: str,
    prefix: str,
    wids: list[str],
    centers: list[list[float]],
    arc: list[float],
    wdir: Path,
    out_dir: Path,
    k_us: float,
    discard_ps: float,
    kbt: float,
    mbar_stride: int,
    n_bins: int,
    expect_passive: bool,
) -> None:
    full_samps: list[list[list[float]]] = []
    h1_samps: list[list[list[float]]] = []
    h2_samps: list[list[list[float]]] = []
    passive_samps: list[list[list[float]]] = []
    proj_full: list[list[float]] = []
    stride = max(1, mbar_stride)

    for wid in wids:
        px = wdir / wid / "us_pullx.xvg"
        if not px.is_file():
            raise SystemExit(f"[{label}] Missing pullx file: {px}")
        rows = read_pullx(px, discard_ps=discard_ps, expect_passive=expect_passive)
        if not rows:
            raise SystemExit(f"[{label}] No samples with t >= {discard_ps} ps in {px}")
        t_mid = 0.5 * (rows[0][0] + rows[-1][0])
        full_samps.append([p for _, p, _ in rows])
        h1_samps.append([p for t, p, _ in rows if t < t_mid])
        h2_samps.append([p for t, p, _ in rows if t >= t_mid])
        passive_samps.append([m for _, _, m in rows])
        proj_full.append([project_arc(p, centers, arc) for _, p, _ in rows[::stride]])

    f_ti, f_tan, f_orth = string_ti_profile(centers, full_samps, k_us)
    f_h1, _, _ = string_ti_profile(centers, h1_samps, k_us)
    f_h2, _, _ = string_ti_profile(centers, h2_samps, k_us)

    with (out_dir / f"{prefix}_pmf_ti.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "win_id", "s4_nm", "pmf_ti_kj_mol", "block_err_kj_mol",
            "pmf_h1_kj_mol", "pmf_h2_kj_mol", "f_tan_kj_mol_nm", "f_orth_kj_mol_nm",
        ])
        for i, wid in enumerate(wids):
            err = 0.5 * abs(f_h1[i] - f_h2[i])
            w.writerow([
                wid, f"{arc[i]:.5f}", f"{f_ti[i]:.3f}", f"{err:.3f}",
                f"{f_h1[i]:.3f}", f"{f_h2[i]:.3f}", f"{f_tan[i]:.2f}", f"{f_orth[i]:.2f}",
            ])

    binder_eb_w01 = (
        mean_std_min([m[2] for m in passive_samps[0]])[0]
        if (expect_passive and passive_samps[0] and len(passive_samps[0][0]) >= 4)
        else math.nan
    )

    diag_cols = [
        "win_id", "s4_target_nm", "n_samples", "drift_4d_nm",
        "proj_s4_mean_nm", "proj_s4_sd_nm", "overlap_next",
        "f_tan_kj_mol_nm", "f_orth_kj_mol_nm",
    ]
    if expect_passive:
        diag_cols.extend([
            "d_dbl_ch1_mean_nm", "d_dbl_ch1_sd_nm",
            "d_dbl_ch3_mean_nm", "d_dbl_ch3_sd_nm",
            "d_binder_eb_mean_nm", "d_binder_eb_sd_nm", "d_binder_eb_delta_w01_nm",
            "d_binder_dbl_mean_nm", "d_binder_dbl_sd_nm", "d_binder_dbl_min_nm",
        ])

    with (out_dir / f"{prefix}_window_diagnostics.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(diag_cols)
        for i, wid in enumerate(wids):
            mu = mean_vec(full_samps[i])
            drift = vnorm(vsub(mu, centers[i]))
            ps = proj_full[i]
            pm = sum(ps) / len(ps)
            psd = math.sqrt(sum((x - pm) ** 2 for x in ps) / max(1, len(ps) - 1))
            ov = hist_overlap(ps, proj_full[i + 1], arc[0], arc[-1]) if i + 1 < len(wids) else math.nan
            row = [
                wid, f"{arc[i]:.5f}", len(full_samps[i]), f"{drift:.4f}",
                f"{pm:.4f}", f"{psd:.4f}", "" if math.isnan(ov) else f"{ov:.3f}",
                f"{f_tan[i]:.2f}", f"{f_orth[i]:.2f}",
            ]
            if expect_passive:
                m_c1, s_c1, _ = mean_std_min([m[0] for m in passive_samps[i]])
                m_c3, s_c3, _ = mean_std_min([m[1] for m in passive_samps[i]])
                m_be, s_be, _ = mean_std_min([m[2] for m in passive_samps[i]])
                m_bd, s_bd, mn_bd = mean_std_min([m[3] for m in passive_samps[i]])
                row.extend([
                    f"{m_c1:.4f}", f"{s_c1:.4f}",
                    f"{m_c3:.4f}", f"{s_c3:.4f}",
                    f"{m_be:.4f}", f"{s_be:.4f}", f"{m_be - binder_eb_w01:+.4f}",
                    f"{m_bd:.4f}", f"{s_bd:.4f}", f"{mn_bd:.4f}",
                ])
            w.writerow(row)

    m_full = [s[::stride] for s in full_samps]
    m_h1 = [s[::stride] for s in h1_samps]
    m_h2 = [s[::stride] for s in h2_samps]

    bc, pmf_mbar, probs_mbar, counts_mbar = solve_mbar_1d(
        centers, arc, m_full, k_us, kbt, n_bins, f_init=[v / kbt for v in f_ti]
    )
    _, pmf_m1, probs_m1, _ = solve_mbar_1d(
        centers, arc, m_h1, k_us, kbt, n_bins, f_init=[v / kbt for v in f_h1]
    )
    _, pmf_m2, probs_m2, _ = solve_mbar_1d(
        centers, arc, m_h2, k_us, kbt, n_bins, f_init=[v / kbt for v in f_h2]
    )

    with (out_dir / f"{prefix}_pmf_mbar.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["s4_nm", "pmf_mbar_kj_mol", "block_err_kj_mol", "pmf_h1_kj_mol", "pmf_h2_kj_mol", "count", "prob"])
        for b in range(n_bins):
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

    ti_bar_i = max(range(len(wids)), key=lambda i: f_ti[i])
    valid_idx = [b for b in range(n_bins) if counts_mbar[b] > 0]
    bar_b = max(valid_idx, key=lambda b: pmf_mbar[b])
    s_bar = bc[bar_b]

    def int_dg(probs: list[float]) -> float:
        p_op = sum(p for p, x in zip(probs, bc) if x < s_bar)
        p_cl = sum(p for p, x in zip(probs, bc) if x >= s_bar)
        return -kbt * math.log(p_cl / p_op) if (p_op > 0 and p_cl > 0) else math.nan

    dg = int_dg(probs_mbar)
    dg1 = int_dg(probs_m1)
    dg2 = int_dg(probs_m2)

    bar_err_ti = 0.5 * abs(f_h1[ti_bar_i] - f_h2[ti_bar_i])
    bar_err_mb = (
        0.5 * abs(pmf_m1[bar_b] - pmf_m2[bar_b])
        if (not math.isnan(pmf_m1[bar_b]) and not math.isnan(pmf_m2[bar_b]))
        else math.nan
    )
    print(f"\n=== {label} (4D pocket arc span {arc[0]:.4f}..{arc[-1]:.4f} nm, {len(wids)} windows, k={k_us:.1f}) ===")
    print(f"String-TI barrier: {f_ti[ti_bar_i]:.2f} +/- {bar_err_ti:.2f} kJ/mol at {wids[ti_bar_i]} (s4={arc[ti_bar_i]:.3f} nm)")
    print(f"String-TI open->closed (w21 - w01): {f_ti[-1] - f_ti[0]:+.2f} kJ/mol")
    print(f"String-tube MBAR barrier: {pmf_mbar[bar_b]:.2f} +/- {bar_err_mb:.2f} kJ/mol at s4={s_bar:.3f} nm")
    print(f"String-tube MBAR integrated dG(open->closed): {dg:+.2f} +/- {0.5 * abs(dg1 - dg2):.2f} kJ/mol (h1={dg1:+.2f}, h2={dg2:+.2f})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--string_csv", type=Path, required=True)
    ap.add_argument("--windows_dir", type=Path, default=None, help="Holo 02-windows directory")
    ap.add_argument("--apo_windows_dir", type=Path, default=None, help="Optional apo 05-string_us/windows directory")
    ap.add_argument("--out_dir", type=Path, required=True)
    ap.add_argument("--k_us", type=float, default=1000.0)
    ap.add_argument("--discard_ns", type=float, default=2.0)
    ap.add_argument("--temp", type=float, default=300.0)
    ap.add_argument("--mbar_stride", type=int, default=20)
    ap.add_argument("--n_bins", type=int, default=44)
    ap.add_argument("--zero_win", default="", help="Optional win_id to shift s4=0.0 (e.g., w01 for ext25)")
    args = ap.parse_args()

    if args.windows_dir is None and args.apo_windows_dir is None:
        raise SystemExit("Provide at least one of --windows_dir or --apo_windows_dir")

    kbt = R_KJ * args.temp
    discard_ps = args.discard_ns * 1000.0
    wids, centers, arc = load_pocket_string(args.string_csv)
    if args.zero_win:
        if args.zero_win not in wids:
            raise SystemExit(f"--zero_win {args.zero_win!r} not found in {args.string_csv}")
        s_off = arc[wids.index(args.zero_win)]
        arc = [v - s_off for v in arc]
    args.out_dir.mkdir(parents=True, exist_ok=True)

    if args.windows_dir is not None:
        analyze_dataset(
            label="Holo 4D Pocket US",
            prefix="holo_4d",
            wids=wids,
            centers=centers,
            arc=arc,
            wdir=args.windows_dir,
            out_dir=args.out_dir,
            k_us=args.k_us,
            discard_ps=discard_ps,
            kbt=kbt,
            mbar_stride=args.mbar_stride,
            n_bins=args.n_bins,
            expect_passive=True,
        )

    if args.apo_windows_dir is not None:
        analyze_dataset(
            label="Apo 4D Pocket Projection",
            prefix="apo_4d",
            wids=wids,
            centers=centers,
            arc=arc,
            wdir=args.apo_windows_dir,
            out_dir=args.out_dir,
            k_us=args.k_us,
            discard_ps=discard_ps,
            kbt=kbt,
            mbar_stride=args.mbar_stride,
            n_bins=args.n_bins,
            expect_passive=False,
        )


if __name__ == "__main__":
    main()
