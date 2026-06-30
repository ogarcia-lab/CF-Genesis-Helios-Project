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

Inputs
------
--binders     CSV with columns: binder_id, sequence   (the designs to screen)
--variants    FASTA of the variant panel: each record id -> antigen sequence
--out_dir     where the per-pair JSONs go (e.g. .../05_af3/inputs)
--manifest    CSV written alongside: pred_id,binder_id,variant_id,binder_seq,variant_seq,json_path
--seed        AF3 model seed (default 1)

pred_id = "<binder_id>__<variant_id>", sanitized to [a-z0-9-] and LOWERCASED, because
AF3 lowercases the job name to form its output directory. The manifest is the source of
truth mapping the (lowercased) pred_id back to the original binder/variant ids.

Usage
-----
    python scripts/emit_af3_jsons.py \\
        --binders  inputs/binders.csv \\
        --variants inputs/variants/panel.fasta \\
        --out_dir  05_af3/inputs \\
        --manifest 05_af3/inputs_manifest.csv \\
        --seed     1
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--binders", required=True, type=Path)
    ap.add_argument("--variants", required=True, type=Path)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    binders = read_binders(args.binders)
    variants = read_fasta(args.variants)
    log.info("Loaded %d binders x %d variants = %d pairs",
             len(binders), len(variants), len(binders) * len(variants))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)

    # collision guard: sanitized+lowercased pred_ids must stay unique
    seen_pred: dict[str, tuple[str, str]] = {}

    n_written = n_skipped = 0
    with open(args.manifest, "w", newline="") as mf:
        w = csv.writer(mf)
        w.writerow(["pred_id", "binder_id", "variant_id", "binder_seq", "variant_seq", "json_path"])
        for bid, bseq in binders:
            for vid, vseq in variants:
                pred_id = f"{bid}__{vid}"
                if pred_id in seen_pred:
                    raise SystemExit(
                        f"pred_id collision {pred_id!r} from {(bid, vid)} and {seen_pred[pred_id]}; "
                        f"make binder/variant ids unique after lowercasing")
                seen_pred[pred_id] = (bid, vid)

                out_json = args.out_dir / f"{pred_id}.json"
                w.writerow([pred_id, bid, vid, bseq, vseq, str(out_json.resolve())])
                if out_json.exists():
                    n_skipped += 1
                    continue
                payload = make_af3_payload(pred_id, vseq, bseq, args.seed)
                out_json.write_text(json.dumps(payload, indent=2))
                n_written += 1

    total = n_written + n_skipped
    chunk = 100
    n_tasks = (total + chunk - 1) // chunk
    log.info("Wrote %d JSONs (%d already existed). Manifest -> %s", n_written, n_skipped, args.manifest)
    log.info("Total pairs: %d", total)
    log.info("To submit on Gemini:")
    log.info("  sbatch --array=1-%d hpc/af3_array.sbatch %s", n_tasks, args.out_dir.parent.resolve())


if __name__ == "__main__":
    main()
