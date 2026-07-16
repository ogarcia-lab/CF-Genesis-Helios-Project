#!/usr/bin/env python3
"""
build_hotspot_map.py -- locate the conserved 651-670 EPCR epitope in every panel variant.

The hotspot-contact screen needs to know, for each AF3 fold, WHICH chain-A residues are "the
epitope" -- but the epitope has no fixed index: chain A is a different CIDR variant in every fold,
each renumbered from 1, and the conserved EPCR site is only ~2-4/20 identical across the 42 CIDR
classes (it is conserved functionally within CIDRa1, not as a linear string). So we align the
reference antigen (8VDL HB3VAR03 CIDRa1.4) to each variant, transfer the 651-670 window into that
variant's own numbering, and record how well-conserved the site is -- because "does the binder touch
the epitope" is only meaningful where the epitope actually exists.

Reference epitope (8VDL chain C 651-670): FDSFFFQVIYKFNEGEAKWN ; core hotspots F655 F656 E666.

Output <out> columns (one row per variant x epitope position):
    variant_id, epitope_label (8VDL 651-670 numbering), ref_aa, var_resid (chain-A, 1-based; NA=gap),
    var_aa, identical, is_core_hotspot
and a per-variant summary to stderr (n mapped / n identical / core-hotspot conservation).

Alignment: global Needleman-Wunsch with BLOSUM62 (embedded; no external deps -- must run in the
plain `helios` env on the cluster). Same-fold CIDR domains align cleanly; divergent variants get a
low conservation score, which is the flag.

Usage
-----
    python3 scripts/build_hotspot_map.py --panel inputs/variants/panel.fasta \\
        --ref cidra1-4-hb3var03-hb3 --out inputs/hotspot_map.csv
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)

EPITOPE_SEQ = "FDSFFFQVIYKFNEGEAKWN"     # 8VDL chain C 651-670
EPITOPE_START = 651                       # 8VDL numbering of EPITOPE_SEQ[0]
CORE_HOTSPOTS = {655, 656, 666}           # F655 F656 E666

_AA = "A R N D C Q E G H I L K M F P S T W Y V B Z X".split()
_BLOSUM62 = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1
-2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1
-1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1
 0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1
""".strip()

_IDX = {a: i for i, a in enumerate(_AA)}
_MAT = [[int(x) for x in row.split()] for row in _BLOSUM62.splitlines()]
GAP = -6


def score(a: str, b: str) -> int:
    ia = _IDX.get(a, _IDX["X"]); ib = _IDX.get(b, _IDX["X"])
    return _MAT[ia][ib]


def nw_align(s: str, t: str) -> tuple[str, str]:
    """Global Needleman-Wunsch (linear gap). Returns aligned (s, t) with '-' for gaps."""
    n, m = len(s), len(t)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * GAP
    for j in range(1, m + 1):
        F[0][j] = j * GAP
    for i in range(1, n + 1):
        si = s[i - 1]
        Fi, Fi1 = F[i], F[i - 1]
        for j in range(1, m + 1):
            Fi[j] = max(Fi1[j - 1] + score(si, t[j - 1]), Fi1[j] + GAP, Fi[j - 1] + GAP)
    # traceback
    ai, aj = [], []
    i, j = n, m
    while i > 0 and j > 0:
        cur = F[i][j]
        if cur == F[i - 1][j - 1] + score(s[i - 1], t[j - 1]):
            ai.append(s[i - 1]); aj.append(t[j - 1]); i -= 1; j -= 1
        elif cur == F[i - 1][j] + GAP:
            ai.append(s[i - 1]); aj.append("-"); i -= 1
        else:
            ai.append("-"); aj.append(t[j - 1]); j -= 1
    while i > 0:
        ai.append(s[i - 1]); aj.append("-"); i -= 1
    while j > 0:
        ai.append("-"); aj.append(t[j - 1]); j -= 1
    return "".join(reversed(ai)), "".join(reversed(aj))


def read_fasta(path: Path) -> dict[str, str]:
    seqs, h = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            h = line[1:].split()[0]; seqs[h] = ""
        elif h:
            seqs[h] += line
    return seqs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, type=Path, help="the 42-variant panel.fasta")
    ap.add_argument("--ref", default="cidra1-4-hb3var03-hb3", help="reference variant id (the 8VDL antigen)")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    seqs = read_fasta(args.panel)
    if args.ref not in seqs:
        raise SystemExit(f"reference {args.ref} not in {args.panel}")
    ref_seq = seqs[args.ref]
    e0 = ref_seq.find(EPITOPE_SEQ)
    if e0 < 0:
        raise SystemExit(f"epitope {EPITOPE_SEQ} not found in reference {args.ref}")
    # reference chain-A (1-based) positions of the epitope window, and their 8VDL labels
    ref_epi_pos = list(range(e0, e0 + len(EPITOPE_SEQ)))            # 0-based indices into ref_seq
    labels = {p: EPITOPE_START + k for k, p in enumerate(ref_epi_pos)}
    log.info("epitope in reference %s at chain-A %d-%d (8VDL %d-%d)",
             args.ref, e0 + 1, e0 + len(EPITOPE_SEQ), EPITOPE_START, EPITOPE_START + len(EPITOPE_SEQ) - 1)

    rows, summary = [], []
    for vid in sorted(seqs):
        var = seqs[vid]
        if vid == args.ref:
            # identity mapping for the reference itself
            mapping = {p: (p, ref_seq[p]) for p in ref_epi_pos}
        else:
            a_ref, a_var = nw_align(ref_seq, var)
            # walk columns, tracking original indices in each sequence
            mapping = {}
            ri = vi = -1
            for cr, cv in zip(a_ref, a_var):
                if cr != "-":
                    ri += 1
                if cv != "-":
                    vi += 1
                if cr != "-" and ri in labels:
                    mapping[ri] = (vi, cv) if cv != "-" else (None, "-")
        n_map = n_id = core_map = core_id = 0
        for p in ref_epi_pos:
            lab = labels[p]; ref_aa = ref_seq[p]
            vpos, vaa = mapping.get(p, (None, "-"))
            identical = (vaa == ref_aa and vaa != "-")
            is_core = lab in CORE_HOTSPOTS
            if vpos is not None:
                n_map += 1
                core_map += is_core
            if identical:
                n_id += 1
                core_id += is_core
            rows.append({"variant_id": vid, "epitope_label": lab, "ref_aa": ref_aa,
                         "var_resid": (vpos + 1) if vpos is not None else "NA",
                         "var_aa": vaa, "identical": int(identical), "is_core_hotspot": int(is_core)})
        summary.append((vid, n_map, n_id, core_map, core_id))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["variant_id", "epitope_label", "ref_aa", "var_resid",
                                           "var_aa", "identical", "is_core_hotspot"])
        w.writeheader(); w.writerows(rows)

    log.info("wrote %s (%d rows, %d variants)", args.out, len(rows), len(summary))
    log.info("per-variant conservation of the 651-670 epitope (mapped/20, identical/20, core 3):")
    for vid, n_map, n_id, core_map, core_id in sorted(summary, key=lambda x: -x[2]):
        flag = "" if n_id >= 10 else ("  <- WEAK" if n_id >= 4 else "  <- SITE ABSENT")
        log.info("  %-34s mapped %2d/20  identical %2d/20  core %d/3%s", vid, n_map, n_id, core_id, flag)


if __name__ == "__main__":
    main()
