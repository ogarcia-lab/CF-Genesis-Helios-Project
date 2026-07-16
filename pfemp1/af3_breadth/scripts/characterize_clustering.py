#!/usr/bin/env python3
"""
characterize_clustering.py -- turn the clustering outputs into a clear, teachable picture.

Runs on Gemini (where the distance matrices live) and writes a self-contained folder of figures
plus a stats summary. Nothing here makes a dedup decision; it just *characterizes* what the
structural (US-align TM, RMSD) and sequence (MMseqs identity) clustering see. The figures are meant
to be looked at by someone new to the project.

Figures (into <out_dir>/figures/):
  1. nn_histograms.png     nearest-neighbour distance per design, one panel per view. "How close is
                           each design to its single most-similar neighbour?" -- the core redundancy
                           picture. A spike near 0 = near-duplicates.
  2. threshold_sweep.png   number of distinct clusters vs the cutoff, per view (single-linkage /
                           connected-components). Shows how the redundancy count depends on where you
                           draw the line -- and why RMSD 2.0 A collapses everything.
  3. cluster_sizes.png     distribution of cluster sizes per view (at the default cutoff). Mostly
                           singletons + a few big groups = a diverse set with a little redundancy.
  4. embedding_tm.png /    2-D classical-MDS "map" of design space from a distance matrix; the members
     embedding_sequence.png of the largest clusters are coloured, everything else grey. Shows the set
                           is spread out (diverse) with a few tight knots (redundant groups).
  5. ari_heatmap.png       method-vs-method agreement (adjusted Rand index). Reveals the block
                           structure: methods agree within a view, but structure and sequence see
                           different redundancy.

Also writes <out_dir>/stats.json (the numbers the report quotes) and copies the medoid PDBs of the
largest structural-TM clusters into <out_dir>/centers/ (with centers_info.csv) so a few cluster
centers can be rendered as structures.

Usage
-----
    python3 scripts/characterize_clustering.py --cluster_dir 07_cluster --out_dir 07_cluster/characterization
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import shutil
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")                     # headless
import matplotlib.pyplot as plt

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)

# (tag, title, x-axis label, default cutoff shown on plots). The cutoffs are overridable at the CLI
# (--tm_cutoff / --rmsd_cutoff / --seq_cutoff) so the marked line matches the clustering that was run.
VIEWS = [
    ("structural_tm",   "Structure (US-align TM)", "1 - TM-score",     0.10),
    ("structural_rmsd", "Structure (RMSD)",        "RMSD (Angstrom)",  0.50),
    ("sequence",        "Sequence (MMseqs id)",    "1 - identity",     0.10),
]
METHODS = ["dbscan", "agglomerative", "gromos", "kmedoids"]


def load_matrix(cluster_dir: Path, tag: str):
    p = cluster_dir / f"dist_{tag}.npy"
    if not p.exists():
        return None
    d = np.asarray(np.load(p), dtype=np.float64)
    d = np.maximum(d, d.T)
    np.fill_diagonal(d, 0.0)
    return d


def nn_distances(d: np.ndarray) -> np.ndarray:
    x = d.copy()
    np.fill_diagonal(x, np.inf)
    return x.min(axis=1)


def read_membership(path: Path) -> dict:
    out = {}
    if path.exists():
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                out[row["binder_id"]] = int(row["cluster_id"])
    return out


# ---------------------------------------------------------------- figure 1: NN histograms -----
def fig_nn_histograms(mats, out_png):
    present = [(tag, title, xlab, cut) for tag, title, xlab, cut in VIEWS if mats.get(tag) is not None]
    fig, axes = plt.subplots(1, len(present), figsize=(5 * len(present), 4.2))
    if len(present) == 1:
        axes = [axes]
    for ax, (tag, title, xlab, cut) in zip(axes, present):
        nn = nn_distances(mats[tag])
        ax.hist(nn, bins=40, color="#4C72B0", edgecolor="white", linewidth=0.3)
        ax.axvline(cut, color="#C44E52", ls="--", lw=1.5, label=f"default cutoff {cut:g}")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel(f"nearest-neighbour distance  ({xlab})")
        ax.set_ylabel("designs")
        med = float(np.median(nn))
        ax.axvline(med, color="#55A868", ls=":", lw=1.3, label=f"median {med:.3f}")
        ax.legend(fontsize=8)
    fig.suptitle("How close is each design to its single most-similar neighbour?", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- figure 2: threshold sweep ----
def fig_threshold_sweep(mats, out_png, n_total):
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse import csr_matrix
    fig, ax = plt.subplots(figsize=(7, 4.6))
    colors = {"structural_tm": "#4C72B0", "structural_rmsd": "#C44E52", "sequence": "#55A868"}
    for tag, title, xlab, cut in VIEWS:
        d = mats.get(tag)
        if d is None:
            continue
        hi = float(np.quantile(nn_distances(d), 0.95)) * 1.5 + 1e-6
        cuts = np.linspace(0, hi, 30)
        ncl = []
        for c in cuts:
            n_comp, _ = connected_components(csr_matrix(d <= c), directed=False)
            ncl.append(n_comp)
        ax.plot(cuts, np.array(ncl) / n_total * 100, label=title, color=colors.get(tag), lw=2)
        ax.axvline(cut, color=colors.get(tag), ls="--", lw=1, alpha=0.6)
    ax.set_xlabel("redundancy cutoff (distance)")
    ax.set_ylabel("distinct clusters (% of designs kept)")
    ax.set_title("Redundancy is a choice: distinct designs vs. where you draw the line\n"
                 "(dashed = current default cutoff; single-linkage)")
    ax.set_ylim(0, 100)
    ax.legend(fontsize=9)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- figure 3: cluster sizes ------
def fig_cluster_sizes(cluster_dir, out_png):
    present = [(tag, title) for tag, title, _, _ in VIEWS
               if (cluster_dir / f"clustering_{tag}" / "gromos" / "membership.csv").exists()]
    fig, axes = plt.subplots(1, len(present), figsize=(5 * len(present), 4.0), sharey=True)
    if len(present) == 1:
        axes = [axes]
    for ax, (tag, title) in zip(axes, present):
        memb = read_membership(cluster_dir / f"clustering_{tag}" / "gromos" / "membership.csv")
        if not memb:
            continue
        _, counts = np.unique(list(memb.values()), return_counts=True)
        maxsz = counts.max()
        bins = np.arange(1, min(maxsz, 30) + 2) - 0.5
        ax.hist(counts, bins=bins, color="#8172B3", edgecolor="white", linewidth=0.3)
        ax.set_yscale("log")
        ax.set_title(f"{title}\n{len(set(memb.values()))} clusters, "
                     f"{int((counts == 1).sum())} singletons, largest {int(maxsz)}", fontsize=10)
        ax.set_xlabel("cluster size (designs)")
    axes[0].set_ylabel("number of clusters (log)")
    fig.suptitle("Cluster-size distribution (GROMOS, default cutoff)", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- figure 4: MDS embedding ------
def classical_mds(d: np.ndarray, k: int = 2, return_spectrum: bool = False):
    """Classical MDS / PCoA. Returns the top-k coordinates (and, optionally, the full eigenvalue
    spectrum, which says how much of the distance structure a k-D map can possibly capture)."""
    n = d.shape[0]
    d2 = d ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ d2 @ J
    vals, vecs = np.linalg.eigh(B)              # all eigenvalues, ascending
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    coords = vecs[:, :k] * np.sqrt(np.clip(vals[:k], 0, None))
    return (coords, vals) if return_spectrum else coords


def mds_spectrum_stats(vals: np.ndarray) -> dict:
    """How faithful is a 2-D MDS map? Reported against the POSITIVE eigenvalue mass.

    Clustering in the embedded space is only defensible if the top axes dominate (i.e. the data is
    genuinely low-dimensional). `neg_frac` is the eigenvalue mass that came out NEGATIVE -- classical
    MDS on a non-Euclidean distance (RMSD, 1-TM, 1-identity all qualify) produces those, and a large
    value means the distances cannot be embedded in Euclidean space at all.
    """
    pos = vals[vals > 0]
    tot = pos.sum()
    cum = np.cumsum(pos) / tot
    return {"var_top2_pct": round(100 * float(vals[:2].sum() / tot), 1),
            "var_top10_pct": round(100 * float(pos[:10].sum() / tot), 1),
            "n_axes_for_90pct": int(np.searchsorted(cum, 0.90) + 1),
            "neg_eigen_mass_pct": round(100 * float(-vals[vals < 0].sum() / tot), 1)}


def fig_embedding(mats, cluster_dir, ids, tag, title, out_png, top_k=8, spectra=None):
    d = mats.get(tag)
    if d is None:
        return
    log.info("  MDS embedding for %s (n=%d) ...", tag, len(ids))
    xy, vals = classical_mds(d, 2, return_spectrum=True)
    sp = mds_spectrum_stats(vals)
    log.info("    top-2 axes explain %.1f%% of the distance structure "
             "(%d axes needed for 90%%; %.1f%% negative/non-Euclidean mass)",
             sp["var_top2_pct"], sp["n_axes_for_90pct"], sp["neg_eigen_mass_pct"])
    if spectra is not None:
        spectra[tag] = sp
    memb = read_membership(cluster_dir / f"clustering_{tag}" / "gromos" / "membership.csv")
    labels = np.array([memb.get(i, -1) for i in ids])
    uniq, counts = np.unique(labels, return_counts=True)
    big = [c for c in uniq[np.argsort(-counts)] if (labels == c).sum() > 1][:top_k]

    fig, ax = plt.subplots(figsize=(6.4, 6.0))
    ax.scatter(xy[:, 0], xy[:, 1], s=6, c="#CCCCCC", alpha=0.5, label="singleton / other", linewidths=0)
    cmap = plt.get_cmap("tab10")
    for i, c in enumerate(big):
        m = labels == c
        ax.scatter(xy[m, 0], xy[m, 1], s=22, color=cmap(i % 10),
                   label=f"cluster ({m.sum()})", edgecolors="k", linewidths=0.3)
    ax.set_title(f"Design-space map: {title}\n"
                 f"(classical MDS; {len(big)} largest clusters coloured)\n"
                 f"top-2 axes explain only {sp['var_top2_pct']}% of the distance structure "
                 f"— read proximity qualitatively", fontsize=10)
    ax.set_xlabel("MDS axis 1"); ax.set_ylabel("MDS axis 2")
    ax.legend(fontsize=7, markerscale=1.2, loc="best")
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- figure 5: ARI heatmap --------
def fig_ari_heatmap(cluster_dir, out_png):
    ag = cluster_dir / "consensus_agreement.csv"
    if not ag.exists():
        return
    vals = {}
    labels = []
    with open(ag, newline="") as fh:
        for row in csv.DictReader(fh):
            a, b, ari = row["a"], row["b"], float(row["ARI"])
            vals[(a, b)] = vals[(b, a)] = ari
            for x in (a, b):
                if x not in labels:
                    labels.append(x)
    n = len(labels)
    M = np.eye(n)
    for i in range(n):
        for j in range(n):
            if i != j:
                M[i, j] = vals.get((labels[i], labels[j]), np.nan)
    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(M, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_title("Method agreement (adjusted Rand index)\n"
                 "bright blocks = agree; structure vs sequence stays dark = they see different redundancy")
    fig.colorbar(im, ax=ax, shrink=0.8, label="ARI")
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- centers for rendering --------
def copy_centers(cluster_dir, out_dir, top_n=6):
    cinfo = cluster_dir / "clustering_structural_tm" / "gromos" / "centers.csv"
    pdb_src = cluster_dir / "clustering_structural_tm" / "gromos" / "centers"
    if not cinfo.exists():
        return []
    rows = []
    with open(cinfo, newline="") as fh:
        rows = sorted(csv.DictReader(fh), key=lambda r: -int(r["cluster_size"]))
    dst = out_dir / "centers"
    dst.mkdir(parents=True, exist_ok=True)
    picked = []
    for r in rows[:top_n]:
        src = pdb_src / f"{r['medoid_id']}.pdb"
        if src.exists():
            shutil.copy2(src, dst / src.name)
            picked.append(r)
    with open(dst / "centers_info.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["cluster_id", "medoid_id", "cluster_size", "mean_intra_dist"])
        w.writeheader(); w.writerows(picked)
    return picked


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cluster_dir", required=True, type=Path)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--top_centers", type=int, default=6)
    ap.add_argument("--tm_cutoff", type=float, help="override the TM cutoff drawn on plots")
    ap.add_argument("--rmsd_cutoff", type=float, help="override the RMSD cutoff drawn on plots")
    ap.add_argument("--seq_cutoff", type=float, help="override the sequence cutoff drawn on plots")
    args = ap.parse_args()

    # keep the marked cutoff lines consistent with the clustering that was actually run
    overrides = {"structural_tm": args.tm_cutoff, "structural_rmsd": args.rmsd_cutoff,
                 "sequence": args.seq_cutoff}
    for i, (tag, title, xlab, cut) in enumerate(VIEWS):
        if overrides[tag] is not None:
            VIEWS[i] = (tag, title, xlab, overrides[tag])

    figs = args.out_dir / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    ids = [ln.strip() for ln in open(args.cluster_dir / "dist_ids.txt") if ln.strip()]
    mats = {tag: load_matrix(args.cluster_dir, tag) for tag, *_ in VIEWS}
    have = [t for t in mats if mats[t] is not None]
    log.info("loaded %d/%d matrices (%s) over %d designs", len(have), len(VIEWS), ", ".join(have), len(ids))

    stats = {"n_designs": len(ids), "views": {}}
    for tag, title, xlab, cut in VIEWS:
        d = mats.get(tag)
        if d is None:
            continue
        nn = nn_distances(d)
        v = {"title": title, "default_cutoff": cut,
             "nn_quantiles": {q: round(float(np.quantile(nn, q)), 4) for q in (0.01, 0.05, 0.1, 0.25, 0.5)}}
        for meth in METHODS:
            memb = read_membership(args.cluster_dir / f"clustering_{tag}" / meth / "membership.csv")
            if memb:
                nc = len(set(memb.values()))
                v.setdefault("methods", {})[meth] = {
                    "n_clusters": nc, "pct_redundant": round(100 * (len(memb) - nc) / len(memb), 1)}
        stats["views"][tag] = v

    log.info("figure 1: nn histograms"); fig_nn_histograms(mats, figs / "nn_histograms.png")
    log.info("figure 2: threshold sweep"); fig_threshold_sweep(mats, figs / "threshold_sweep.png", len(ids))
    log.info("figure 3: cluster sizes"); fig_cluster_sizes(args.cluster_dir, figs / "cluster_sizes.png")
    log.info("figure 4: MDS embeddings")
    spectra = {}
    fig_embedding(mats, args.cluster_dir, ids, "structural_tm", "Structure (US-align TM)",
                  figs / "embedding_tm.png", spectra=spectra)
    fig_embedding(mats, args.cluster_dir, ids, "structural_rmsd", "Structure (RMSD, 0.5 A)",
                  figs / "embedding_rmsd.png", spectra=spectra)
    fig_embedding(mats, args.cluster_dir, ids, "sequence", "Sequence (MMseqs identity)",
                  figs / "embedding_sequence.png", spectra=spectra)
    log.info("figure 5: ARI heatmap"); fig_ari_heatmap(args.cluster_dir, figs / "ari_heatmap.png")
    picked = copy_centers(args.cluster_dir, args.out_dir, args.top_centers)
    stats["rendered_centers"] = [{"cluster_id": r["cluster_id"], "medoid_id": r["medoid_id"],
                                  "cluster_size": r["cluster_size"]} for r in picked]

    stats["mds_spectrum"] = spectra   # how faithful each 2-D map is (see mds_spectrum_stats)
    (args.out_dir / "stats.json").write_text(json.dumps(stats, indent=2))
    log.info("wrote figures -> %s", figs)
    log.info("wrote stats  -> %s", args.out_dir / "stats.json")
    log.info("copied %d cluster-center PDBs -> %s", len(picked), args.out_dir / "centers")
    log.info("DONE. Bring home: %s  (small: PNGs + json + a few PDBs)", args.out_dir)


if __name__ == "__main__":
    main()
