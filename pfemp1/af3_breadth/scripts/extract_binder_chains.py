#!/usr/bin/env python3
"""
extract_binder_chains.py -- pull the minibinder (chain B) out of the AF3 breadth-screen
complexes, one representative structure per binder, ready for structural clustering.

Why this exists
---------------
Latent-X shipped us *sequences*, not coordinates: the LX dump's `binder_file` column points
at LX's own upload paths (`uploads/<uuid>.cif`), which we never received (see
pfemp1/data/lx/README.md). The only 3D coordinates that exist for the 21,759 designs are the
AF3 breadth-screen predictions, which are *complexes*:

    05_af3/outputs/<binder_id>__<variant_id>/<pred_id>_model.cif
        chain A = variant antigen (PfEMP1 CIDR)
        chain B = minibinder            <-- what we want

Each binder is folded against up to 42 variants, so it has up to 42 complexes. For clustering
we want ONE structure per binder, so we pick a representative fold and write out its chain B.

Representative choice (a real decision -- do not let it be silent)
-----------------------------------------------------------------
Default: the fold against `--ref_variant` (default `cidra1-4-hb3var03-hb3`, the on-target
HB3VAR03 CIDRa1.4 variant = the 8VDL antigen the designs were made against). If a binder has
no fold against the reference variant, fall back to its first available variant (sorted, so
the choice is deterministic and reproducible); `--strict_ref` skips those binders instead.
`--report` prints how many binders came from the reference vs. a fallback.

The binder's own fold is essentially the design's structure and should be near-identical
across the 42 partners, so this choice is expected to be low-stakes -- but it IS a choice, and
it is recorded per binder in the index CSV so any downstream number traces back to a file.

Outputs
-------
    <out_dir>/pdbs/<binder_id>.pdb        one chain, ready for foldseek
    <out_dir>/extracted_index.csv         binder_id,pred_id,variant_id,source_cif,n_res,ref_hit,binder_plddt

`binder_plddt` is the mean over chain-B CA atoms of the AF3 per-residue confidence (AF3 stores
pLDDT in the mmCIF B-factor column). It is what the downstream confidence gate thresholds on: a
design whose representative fold is low-confidence is not a trustworthy structure to cluster, nor
to show as a cluster center on a slide.

Usage
-----
    python3 scripts/extract_binder_chains.py \\
        --af3_out_dir /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs \\
        --out_dir     07_cluster
    # smoke test on a handful first:
    #   ... --limit 10 --out_dir /tmp/cluster_smoke
"""

from __future__ import annotations

import argparse
import csv
import logging
import sys
import os
import shlex
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)   # stdout, so Slurm progress lands in the .out log
log = logging.getLogger(__name__)

# The on-target antigen: HB3VAR03 CIDRa1.4 -- the 8VDL variant the designs were generated
# against. Present in inputs/variants/panel.fasta as this id.
DEFAULT_REF_VARIANT = "cidra1-4-hb3var03-hb3"

# pred_id = "<binder_id>__<variant_id>" (double underscore), lowercased -- see emit_af3_jsons.py
SEP = "__"

BACKBONE_ONLY = {"N", "CA", "C", "O"}


def parse_cif_chain(cif_path: Path, chain: str) -> list[dict]:
    """Return the atom records of one chain from an AF3 mmCIF.

    Minimal _atom_site loop parser -- no gemmi/biopython dependency, because this has to run
    inside whatever plain python the cluster hands us. Prefers auth_asym_id (what AF3 labels
    the chains in its output) and falls back to label_asym_id.
    """
    atoms: list[dict] = []
    cols: dict[str, int] = {}
    in_loop = False
    in_data = False

    with open(cif_path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                if not in_loop:                      # first header line of the atom_site loop
                    in_loop, cols = True, {}
                cols[s.split(".", 1)[1].split()[0]] = len(cols)
                continue
            if in_loop and not in_data:
                if not s or s.startswith("#"):
                    continue
                in_data = True                       # first data row
            if in_data:
                if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                    break                            # end of the loop
                f = shlex.split(s) if ('"' in s or "'" in s) else s.split()
                if len(f) < len(cols):
                    continue
                get = lambda k, d="": f[cols[k]] if k in cols else d  # noqa: E731
                if get("group_PDB", "ATOM") not in ("ATOM", "HETATM"):
                    continue
                cid = get("auth_asym_id") or get("label_asym_id")
                if cid != chain:
                    continue
                alt = get("label_alt_id", ".")
                if alt not in (".", "?", "", "A"):   # keep only the primary altloc
                    continue
                atoms.append({
                    "name": get("label_atom_id").strip('"'),
                    "resn": get("label_comp_id"),
                    "resi": get("auth_seq_id") or get("label_seq_id"),
                    "x": float(get("Cartn_x")), "y": float(get("Cartn_y")), "z": float(get("Cartn_z")),
                    "occ": float(get("occupancy", "1.00") or 1.00),
                    "b": float(get("B_iso_or_equiv", "0.00") or 0.00),
                    "elem": get("type_symbol"),
                })
    return atoms


def write_pdb(atoms: list[dict], out_path: Path, chain_id: str) -> int:
    """Write atoms as a single-chain PDB. Returns the residue count."""
    seen: set[str] = set()
    with open(out_path, "w") as fh:
        for i, a in enumerate(atoms, start=1):
            seen.add(a["resi"])
            # PDB atom-name column rule: 1-char elements start in col 14, else col 13.
            nm = a["name"]
            name = f" {nm:<3s}" if len(nm) < 4 and len(a["elem"]) == 1 else f"{nm:<4s}"
            fh.write(
                f"ATOM  {i:5d} {name}{'':1s}{a['resn']:>3s} {chain_id:1s}"
                f"{int(a['resi']):4d}{'':1s}   "
                f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}"
                f"{a['occ']:6.2f}{a['b']:6.2f}          {a['elem']:>2s}\n"
            )
        fh.write("TER\nEND\n")
    return len(seen)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--af3_out_dir", required=True, type=Path,
                    help="the 05_af3/outputs tree (one dir per <binder>__<variant> fold)")
    ap.add_argument("--out_dir", required=True, type=Path,
                    help="writes <out_dir>/pdbs/ and <out_dir>/extracted_index.csv")
    ap.add_argument("--ref_variant", default=DEFAULT_REF_VARIANT,
                    help=f"representative fold to take chain B from (default: {DEFAULT_REF_VARIANT}, "
                         "the on-target 8VDL HB3VAR03 CIDRa1.4 antigen)")
    ap.add_argument("--strict_ref", action="store_true",
                    help="skip binders with no fold against --ref_variant instead of falling back "
                         "to their first available variant")
    ap.add_argument("--binder_chain", default="B", help="chain to extract (AF3: A=variant, B=binder)")
    ap.add_argument("--out_chain", default="A", help="chain id to write in the output PDB")
    ap.add_argument("--backbone_only", action="store_true",
                    help="write only N/CA/C/O (foldseek needs backbone; smaller files)")
    ap.add_argument("--limit", type=int, default=0, help="stop after N binders (smoke test)")
    args = ap.parse_args()

    pdb_dir = args.out_dir / "pdbs"
    pdb_dir.mkdir(parents=True, exist_ok=True)

    # 1. index the outputs tree: binder_id -> {variant_id: fold_dir}. One scandir pass; the
    #    tree is hundreds of thousands of dirs, so do NOT glob it repeatedly.
    log.info("scanning %s ...", args.af3_out_dir)
    by_binder: dict[str, dict[str, str]] = {}
    n_dirs = n_skipped = 0
    with os.scandir(args.af3_out_dir) as it:
        for e in it:
            if not e.is_dir():
                continue
            n_dirs += 1
            if SEP not in e.name:
                n_skipped += 1
                continue
            bid, vid = e.name.split(SEP, 1)
            by_binder.setdefault(bid, {})[vid] = e.name
    log.info("found %d fold dirs -> %d distinct binders (%d dirs skipped: no '%s')",
             n_dirs, len(by_binder), n_skipped, SEP)

    # 2. one representative fold per binder -> chain B -> pdb
    rows = []
    n_ref = n_fallback = n_nocif = n_empty = 0
    for bid in sorted(by_binder):
        if args.limit and len(rows) >= args.limit:
            break
        variants = by_binder[bid]
        if args.ref_variant in variants:
            vid, ref_hit = args.ref_variant, 1
            n_ref += 1
        elif args.strict_ref:
            continue
        else:
            vid, ref_hit = sorted(variants)[0], 0   # deterministic fallback
            n_fallback += 1

        fold_dir = args.af3_out_dir / variants[vid]
        cifs = sorted(fold_dir.glob("*_model.cif")) or sorted(fold_dir.glob("*.cif"))
        if not cifs:
            n_nocif += 1
            continue
        cif = cifs[0]

        atoms = parse_cif_chain(cif, args.binder_chain)
        if not atoms:
            log.warning("no chain %s atoms in %s", args.binder_chain, cif)
            n_empty += 1
            continue

        # mean CA pLDDT (AF3 writes per-residue pLDDT into the B-factor column) -- the confidence
        # gate thresholds on this. Compute BEFORE any backbone-only filter (CA survives it anyway).
        ca_b = [a["b"] for a in atoms if a["name"] == "CA"]
        binder_plddt = round(sum(ca_b) / len(ca_b), 2) if ca_b else ""

        if args.backbone_only:
            atoms = [a for a in atoms if a["name"] in BACKBONE_ONLY]

        out_pdb = pdb_dir / f"{bid}.pdb"
        n_res = write_pdb(atoms, out_pdb, args.out_chain)
        rows.append({"binder_id": bid, "pred_id": variants[vid], "variant_id": vid,
                     "source_cif": str(cif), "n_res": n_res, "ref_hit": ref_hit,
                     "binder_plddt": binder_plddt})
        if len(rows) % 500 == 0:
            log.info("  ... %d binders extracted", len(rows))

    index_csv = args.out_dir / "extracted_index.csv"
    with open(index_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["binder_id", "pred_id", "variant_id",
                                           "source_cif", "n_res", "ref_hit", "binder_plddt"])
        w.writeheader()
        w.writerows(rows)

    log.info("wrote %d binder PDBs -> %s", len(rows), pdb_dir)
    log.info("  representative fold: %d from ref variant %s, %d from a fallback variant",
             n_ref, args.ref_variant, n_fallback)
    if n_nocif or n_empty:
        log.warning("  skipped: %d fold dirs with no CIF (unfinished), %d with no chain %s",
                    n_nocif, n_empty, args.binder_chain)
    lens = sorted({r["n_res"] for r in rows})
    log.info("  residue counts observed: %s", lens if len(lens) <= 5 else f"{lens[0]}..{lens[-1]}")
    plddts = sorted(r["binder_plddt"] for r in rows if r["binder_plddt"] != "")
    if plddts:
        n = len(plddts)
        med = plddts[n // 2]
        log.info("  binder pLDDT: min %.1f  median %.1f  max %.1f  (gate the low tail before clustering)",
                 plddts[0], med, plddts[-1])
    log.info("index -> %s", index_csv)


if __name__ == "__main__":
    main()
