#!/usr/bin/env python3
"""
emit_af3_jsons.py -- build AlphaFold3 two-chain (minibinder x variant) JSON inputs
for a cross-variant breadth screen.

For every (binder, variant) pair we emit one AF3 job whose two protein chains are:
    chain A = variant antigen   (the PfEMP1 CIDR target sequence)
    chain B = minibinder        (the de novo design)
AF3 then reports an interface ipTM for the A:B pair; high ipTM against MANY variants
== broad recognition, which is the whole point of this project.

This mirrors the episcaf / run_pfemp1_scaffold AF3 convention exactly, with one change:
those folded the *monomer* (chain A only) for refold RMSD; here we fold the *complex*
and read interface ipTM. Everything else is identical and deliberate:
  - single-sequence MSA  (unpairedMsa == pairedMsa == ">query\\n<seq>"), templates: []
    => --norun_data_pipeline on the cluster, no DB search, fully reproducible.
  - one model seed (default 1), matching Lawson / the scaffold run.

Scale note: at ~1M pairs we do NOT pre-emit every JSON into one directory. Each fold task
emits only its own pair-index slice (see hpc/af3_array.sbatch). This script supports that:

  --manifest-only   write just the pred_id->binder/variant map for ALL pairs (3 cols, no
                    JSON files; ~1.5 s for ~1M rows). This is the only up-front step; it also
                    runs the global pred_id uniqueness guard. Read by extract_iptm.py.
  --start/--count   write JSON files for pair indices [start, start+count) only. Index =
                    b_i*nv + v_i (binders x variants in file order), so task T owns a fixed,
                    reproducible slice. count=0 means to the end.
  (neither)         write all JSONs (+ optional --manifest) -- the simple local/small path.

Inputs
------
--binders        CSV with columns: binder_id, sequence   (the designs to screen)
--variants       FASTA of the variant panel: each record id -> antigen sequence
--out_dir        where the per-pair JSONs go (required unless --manifest-only)
--manifest       CSV written alongside: pred_id,binder_id,variant_id (the slim index map)
--seed           AF3 model seed (default 1)

pred_id = "<binder_id>__<variant_id>", sanitized to [a-z0-9-] and LOWERCASED, because
AF3 lowercases the job name to form its output directory. The manifest maps the (lowercased)
pred_id back to the original binder/variant ids.

Usage
-----
    # cluster: one fast manifest, then each array task self-emits its slice
    python scripts/emit_af3_jsons.py --binders inputs/binders.csv \\
        --variants inputs/variants/panel.fasta \\
        --manifest 05_af3/inputs_manifest.csv --manifest-only

    # local/small: emit everything at once
    python scripts/emit_af3_jsons.py --binders inputs/binders.csv \\
        --variants inputs/variants/panel.fasta --out_dir 05_af3/inputs --seed 1
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import re
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger(__name__)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
_ID_CLEAN = re.compile(r"[^a-z0-9]+")


def sanitize_id(raw: str) -> str:
    """Lowercase and collapse to [a-z0-9-]; AF3 lowercases names for output dirs."""
    s = _ID_CLEAN.sub("-", raw.strip().lower()).strip("-")
    if not s:
        raise ValueError(f"id {raw!r} sanitizes to empty")
    return s


def clean_seq(raw: str) -> str:
    s = "".join(raw.split()).upper()
    bad = sorted(set(s) - VALID_AA)
    if bad:
        raise ValueError(f"non-standard residues {bad} in sequence")
    if not s:
        raise ValueError("empty sequence")
    return s


def read_binders(path: Path) -> list[tuple[str, str]]:
    """CSV -> [(binder_id, sequence)]. Accepts a header with binder_id/sequence (any case)."""
    out: list[tuple[str, str]] = []
    with open(path, newline="") as f:
        rdr = csv.DictReader(f)
        cols = {c.lower().strip(): c for c in (rdr.fieldnames or [])}
        id_col = next((cols[k] for k in ("binder_id", "id", "name", "design") if k in cols), None)
        seq_col = next((cols[k] for k in ("sequence", "seq", "binder_seq") if k in cols), None)
        if not id_col or not seq_col:
            raise SystemExit(
                f"binders CSV needs an id column (binder_id/id/name) and a sequence column; "
                f"got {rdr.fieldnames}"
            )
        for i, row in enumerate(rdr, 1):
            bid = sanitize_id(row[id_col])
            seq = clean_seq(row[seq_col])
            out.append((bid, seq))
    if not out:
        raise SystemExit(f"no binders read from {path}")
    return out


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Minimal FASTA -> [(variant_id, sequence)]. id = first token after '>'."""
    out: list[tuple[str, str]] = []
    name = None
    buf: list[str] = []

    def flush():
        if name is not None:
            out.append((sanitize_id(name), clean_seq("".join(buf))))

    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                flush()
                name = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line)
    flush()
    if not out:
        raise SystemExit(f"no records read from {path}")
    return out


def make_af3_payload(name: str, variant_seq: str, binder_seq: str, seed: int) -> dict:
    """Two protein chains, single-sequence MSA each (no DB search under --norun_data_pipeline)."""
    def chain(cid: str, seq: str) -> dict:
        msa = f">query\n{seq}\n"
        return {"protein": {"id": cid, "sequence": seq,
                            "unpairedMsa": msa, "pairedMsa": msa, "templates": []}}
    return {
        "name": name,
        "modelSeeds": [seed],
        "sequences": [chain("A", variant_seq), chain("B", binder_seq)],
        "dialect": "alphafold3",
        "version": 1,
    }


def write_manifest(binders, variants, manifest: Path) -> int:
    """Write the pred_id->(binder,variant) map for ALL pairs (cheap: no JSON files; seconds
    even at ~1M rows). Only the 3 columns extract_iptm.py needs -- not the sequences, which
    would bloat a million-row manifest to hundreds of MB. The global uniqueness guard runs
    here, once, over every pair."""
    manifest.parent.mkdir(parents=True, exist_ok=True)
    seen_pred: dict[str, tuple[str, str]] = {}
    n = 0
    with open(manifest, "w", newline="") as mf:
        w = csv.writer(mf)
        w.writerow(["pred_id", "binder_id", "variant_id"])
        for bid, _bseq in binders:
            for vid, _vseq in variants:
                pred_id = f"{bid}__{vid}"
                if pred_id in seen_pred:
                    raise SystemExit(
                        f"pred_id collision {pred_id!r} from {(bid, vid)} and {seen_pred[pred_id]}; "
                        f"make binder/variant ids unique after lowercasing")
                seen_pred[pred_id] = (bid, vid)
                w.writerow([pred_id, bid, vid])
                n += 1
    log.info("Manifest: %d pairs -> %s", n, manifest)
    return n


def write_slice(binders, variants, out_dir: Path, start: int, count: int, seed: int) -> tuple[int, int]:
    """Write JSON files for pair indices [start, start+count) only. Index = b_i*nv + v_i,
    matching the binders x variants (file order) nested enumeration. O(count), so a fold
    task materializes only its own ~100 JSONs -- no million-file directory, no global emit."""
    out_dir.mkdir(parents=True, exist_ok=True)
    nb, nv = len(binders), len(variants)
    total = nb * nv
    end = total if count <= 0 else min(total, start + count)
    n_written = n_skipped = 0
    for idx in range(start, end):
        bid, bseq = binders[idx // nv]
        vid, vseq = variants[idx % nv]
        out_json = out_dir / f"{bid}__{vid}.json"
        if out_json.exists():
            n_skipped += 1
            continue
        out_json.write_text(json.dumps(make_af3_payload(f"{bid}__{vid}", vseq, bseq, seed), indent=2))
        n_written += 1
    return n_written, n_skipped


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--binders", required=True, type=Path)
    ap.add_argument("--variants", required=True, type=Path)
    ap.add_argument("--out_dir", type=Path,
                    help="where JSONs go (required unless --manifest-only)")
    ap.add_argument("--manifest", type=Path,
                    help="write the full pred_id map here (all pairs); optional")
    ap.add_argument("--manifest-only", dest="manifest_only", action="store_true",
                    help="write only the manifest (no JSON files); fast, for the index map")
    ap.add_argument("--start", type=int, default=0,
                    help="first pair index to emit (for per-task sharding)")
    ap.add_argument("--count", type=int, default=0,
                    help="number of pairs to emit from --start (0 = to the end)")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    binders = read_binders(args.binders)
    variants = read_fasta(args.variants)
    total = len(binders) * len(variants)
    log.info("Loaded %d binders x %d variants = %d pairs", len(binders), len(variants), total)

    if args.manifest_only:
        if not args.manifest:
            raise SystemExit("--manifest-only needs --manifest")
        write_manifest(binders, variants, args.manifest)
        return

    if not args.out_dir:
        raise SystemExit("--out_dir is required unless --manifest-only")
    if args.manifest:
        write_manifest(binders, variants, args.manifest)

    nw, ns = write_slice(binders, variants, args.out_dir, args.start, args.count, args.seed)
    span = f"[{args.start}, {args.start + (args.count or total - args.start)})"
    log.info("Wrote %d JSONs (%d already existed) for pair slice %s -> %s",
             nw, ns, span, args.out_dir)
    if args.start == 0 and args.count == 0:
        n_tasks = (total + 99) // 100
        log.info("Full run: %d pairs, submit  sbatch --array=1-%d%%50 hpc/af3_array.sbatch <run_dir>",
                 total, n_tasks)


if __name__ == "__main__":
    main()
