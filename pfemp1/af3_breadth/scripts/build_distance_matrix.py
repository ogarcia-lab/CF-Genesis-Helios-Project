#!/usr/bin/env python3
"""
build_distance_matrix.py -- the shared substrate for redundancy clustering.

DBSCAN, GROMOS, hierarchical, k-medoids are all just different ways to cut the SAME pairwise
similarity structure. So we compute that structure once, here, and every clustering method reads
it. This also makes the cross-method comparison honest: same input, different partitions.

Two modes:

  --mode structural   all-vs-all US-align (a.k.a. USalign / TM-align) over the per-binder PDBs.
                      US-align reports TM-score AND RMSD for every pair in one pass, so we get
                      both a fold-level (TM) and an Angstrom-level (RMSD) view. All designs are
                      103 aa, so TM and RMSD are directly comparable across pairs.
                      Writes:  dist_structural_tm.npy   (distance = 1 - TM)
                               dist_structural_rmsd.npy (distance = RMSD, Angstrom)

  --mode sequence     all-vs-all MMseqs2 sequence identity over the binder sequences.
                      Writes:  dist_sequence.npy        (distance = 1 - fractional identity)

Both modes also write:
    <prefix>_ids.txt              row/col order (one binder_id per line) -- the key for every matrix
    <prefix>_nn.csv               each binder's nearest neighbour + its distance (redundancy diagnostic)
    <prefix>_hist.txt             histogram of nearest-neighbour distances (where to put the cutoff)

The nearest-neighbour distribution is the thing to look at BEFORE choosing a redundancy threshold:
a spike near 0 = near-duplicate designs; the cutoff goes where that spike ends. Do not guess the
threshold -- read it off this.

External tools ([verify] on Gemini -- the sbatch checks for them):
    USalign   https://zhanggroup.org/US-align/   (all-vs-all: `USalign -dir <folder> <list> -outfmt 2`)
    mmseqs    https://github.com/soedinglab/MMseqs2

Usage
-----
    # structural (needs the pdbs/ dir from extract_binder_chains.py):
    python3 scripts/build_distance_matrix.py --mode structural \\
        --pdb_dir 07_cluster/pdbs --ids 07_cluster/gated_ids.txt \\
        --out_prefix 07_cluster/dist --threads 16

    # sequence (needs binders.csv, subset to the gated ids):
    python3 scripts/build_distance_matrix.py --mode sequence \\
        --binders inputs/binders.csv --ids 07_cluster/gated_ids.txt \\
        --out_prefix 07_cluster/dist --threads 16
"""

from __future__ import annotations

import argparse
import csv
import logging
import subprocess
import tempfile
from pathlib import Path

import numpy as np

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)


def read_ids(path: Path) -> list[str]:
    return [ln.strip() for ln in open(path) if ln.strip()]


# ------------------------------------------------------------------ structural (US-align) ----
def build_structural(pdb_dir: Path, ids: list[str], threads: int) -> tuple[np.ndarray, np.ndarray]:
    """All-vs-all US-align. Returns (tm_dist, rmsd_dist), both symmetric NxN with 0 diagonal.

    US-align `-dir <folder> <list> -outfmt 2` aligns every pair of structures named in <list>
    and prints one tab-separated row per pair. -outfmt 2 columns:
        #PDBchain1  PDBchain2  TM1  TM2  RMSD  ID1  ID2  IDali  L1  L2  Lali
    TM1 is normalised by the length of structure 1, TM2 by structure 2; equal length here, so we
    take max(TM1, TM2) as the fold similarity. Distance_tm = 1 - TM, Distance_rmsd = RMSD.
    """
    idx = {i: k for k, i in enumerate(ids)}
    n = len(ids)
    tm = np.zeros((n, n), dtype=np.float32)
    rmsd = np.zeros((n, n), dtype=np.float32)
    seen = np.zeros((n, n), dtype=bool)

    with tempfile.TemporaryDirectory() as td:
        listfile = Path(td) / "chain_list"
        # US-align -dir expects filenames relative to <folder>; our files are <binder_id>.pdb.
        with open(listfile, "w") as fh:
            for i in ids:
                fh.write(f"{i}.pdb\n")

        cmd = ["USalign", "-dir", str(pdb_dir) + "/", str(listfile), "-outfmt", "2"]
        log.info("running: %s", " ".join(cmd))
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1)
        npair = 0
        assert proc.stdout is not None
        for line in proc.stdout:
            if not line or line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 5:
                continue
            a = Path(f[0]).name[:-4] if f[0].endswith(".pdb") else Path(f[0]).stem
            b = Path(f[1]).name[:-4] if f[1].endswith(".pdb") else Path(f[1]).stem
            if a not in idx or b not in idx:
                continue
            try:
                tm1, tm2, rms = float(f[2]), float(f[3]), float(f[4])
            except ValueError:
                continue
            ia, ib = idx[a], idx[b]
            d_tm = 1.0 - max(tm1, tm2)
            tm[ia, ib] = tm[ib, ia] = d_tm
            rmsd[ia, ib] = rmsd[ib, ia] = rms
            seen[ia, ib] = seen[ib, ia] = True
            npair += 1
        ret = proc.wait()
        if ret != 0:
            raise SystemExit(f"USalign exited {ret}")
    log.info("parsed %d aligned pairs", npair)

    off = ~seen & ~np.eye(n, dtype=bool)
    missing = int(off.sum()) // 2
    if missing:
        # Unaligned pairs (US-align skips very dissimilar ones) => maximally distant.
        log.warning("%d pairs had no US-align row; setting them to max distance", missing)
        tm[off] = 1.0
        rmsd[off] = float(np.nanmax(rmsd)) if npair else 99.0
    np.fill_diagonal(tm, 0.0)
    np.fill_diagonal(rmsd, 0.0)
    return tm, rmsd


# ------------------------------------------------------------------ sequence (MMseqs2) --------
def build_sequence(binders_csv: Path, ids: list[str], threads: int) -> np.ndarray:
    """All-vs-all MMseqs2 identity. Returns symmetric NxN distance (1 - fractional identity)."""
    idset = set(ids)
    seqs = {}
    with open(binders_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            bid = row.get("binder_id") or row.get("id") or row.get("name")
            if bid in idset:
                seqs[bid] = row["sequence"]
    missing = idset - set(seqs)
    if missing:
        raise SystemExit(f"{len(missing)} ids not found in {binders_csv} (e.g. {sorted(missing)[:3]})")

    idx = {i: k for k, i in enumerate(ids)}
    n = len(ids)
    dist = np.ones((n, n), dtype=np.float32)   # default: maximally distant (0 identity)

    with tempfile.TemporaryDirectory() as td:
        tp = Path(td)
        fasta = tp / "binders.fasta"
        with open(fasta, "w") as fh:
            for i in ids:
                fh.write(f">{i}\n{seqs[i]}\n")
        res_m8 = tp / "res.m8"
        # easy-search self-vs-self; -s high sensitivity, --max-seqs large so we don't truncate
        # neighbours in a redundant set. Output default m8: query target pident ... (col3 = pident %).
        cmd = ["mmseqs", "easy-search", str(fasta), str(fasta), str(res_m8), str(tp / "tmp"),
               "-s", "7.5", "--max-seqs", str(min(n, 4000)), "--threads", str(threads),
               "-e", "1000", "--alignment-mode", "3"]
        log.info("running: %s", " ".join(cmd))
        subprocess.run(cmd, check=True)

        npair = 0
        with open(res_m8) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) < 3:
                    continue
                q, t, pid = f[0], f[1], float(f[2])
                if q not in idx or t not in idx:
                    continue
                d = 1.0 - pid / 100.0
                ia, ib = idx[q], idx[t]
                # keep the closest (highest identity) if a pair appears more than once
                if d < dist[ia, ib]:
                    dist[ia, ib] = dist[ib, ia] = d
                npair += 1
    log.info("parsed %d identity pairs", npair)
    np.fill_diagonal(dist, 0.0)
    return dist


# ------------------------------------------------------------------ diagnostics ---------------
def write_diagnostics(dist: np.ndarray, ids: list[str], out_prefix: Path, tag: str) -> None:
    n = len(ids)
    d = dist.copy()
    np.fill_diagonal(d, np.inf)
    nn_idx = d.argmin(axis=1)
    nn_dist = d[np.arange(n), nn_idx]

    nn_csv = Path(f"{out_prefix}_{tag}_nn.csv")
    with open(nn_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["binder_id", "nearest_id", "nearest_dist"])
        for i in range(n):
            w.writerow([ids[i], ids[nn_idx[i]], f"{nn_dist[i]:.4f}"])

    finite = nn_dist[np.isfinite(nn_dist)]
    hist_txt = Path(f"{out_prefix}_{tag}_hist.txt")
    with open(hist_txt, "w") as fh:
        fh.write(f"# nearest-neighbour distance distribution ({tag}), n={n}\n")
        fh.write("# put the redundancy cutoff where the near-zero spike ends.\n")
        if finite.size:
            counts, edges = np.histogram(finite, bins=25)
            for c, lo, hi in zip(counts, edges[:-1], edges[1:]):
                bar = "#" * int(50 * c / max(counts.max(), 1))
                fh.write(f"{lo:6.3f}-{hi:6.3f} | {c:6d} {bar}\n")
            for q in (0.01, 0.05, 0.1, 0.25, 0.5):
                fh.write(f"# quantile {q:>4}: {np.quantile(finite, q):.4f}\n")
    log.info("[%s] nearest-neighbour: min %.4f  median %.4f  -> %s , %s",
             tag, float(finite.min()) if finite.size else float("nan"),
             float(np.median(finite)) if finite.size else float("nan"), nn_csv, hist_txt)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", required=True, choices=["structural", "sequence"])
    ap.add_argument("--out_prefix", required=True, type=Path)
    ap.add_argument("--ids", required=True, type=Path, help="binder ids to include, one per line")
    ap.add_argument("--pdb_dir", type=Path, help="[structural] dir of <binder_id>.pdb")
    ap.add_argument("--binders", type=Path, help="[sequence] binders.csv (binder_id,sequence)")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    ids = read_ids(args.ids)
    log.info("%s distance matrix over %d binders", args.mode, len(ids))
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    ids_out = Path(f"{args.out_prefix}_ids.txt")
    ids_out.write_text("\n".join(ids) + "\n")

    if args.mode == "structural":
        if not args.pdb_dir:
            raise SystemExit("--pdb_dir required for --mode structural")
        tm, rmsd = build_structural(args.pdb_dir, ids, args.threads)
        np.save(f"{args.out_prefix}_structural_tm.npy", tm)
        np.save(f"{args.out_prefix}_structural_rmsd.npy", rmsd)
        write_diagnostics(tm, ids, args.out_prefix, "structural_tm")
        write_diagnostics(rmsd, ids, args.out_prefix, "structural_rmsd")
        log.info("wrote %s_structural_tm.npy and _structural_rmsd.npy", args.out_prefix)
    else:
        if not args.binders:
            raise SystemExit("--binders required for --mode sequence")
        dist = build_sequence(args.binders, ids, args.threads)
        np.save(f"{args.out_prefix}_sequence.npy", dist)
        write_diagnostics(dist, ids, args.out_prefix, "sequence")
        log.info("wrote %s_sequence.npy", args.out_prefix)


if __name__ == "__main__":
    main()
