#!/usr/bin/env python3
"""
emit_antigen_jsons.py -- fold each CIDR variant ANTIGEN ALONE, two ways, to find out whether our
AF3 recipe can fold the target at all.

Why this run exists
-------------------
Every fold in af3_callouts38 came back with the antigen at median pLDDT 36-40 and 200+/252 residues
below 50 -- the target is not folded, so no interface to it can mean anything. The complexes tangle
two unknowns (does the target fold / does the binder dock); dropping the binder removes one. And
unlike a complex, an antigen-only prediction can be scored against GROUND TRUTH: 8VDL is a crystal
structure of this exact domain.

The two recipes
---------------
    A  "current"   unpairedMsa == pairedMsa == ">query\\n<seq>", templates: []
                   -> run WITH --norun_data_pipeline. This is exactly the pinned convention used by
                      af3_breadth and af3_callouts38. It is the CONTROL: it should reproduce the
                      failure, and if it does not, our diagnosis is wrong.

    B  "pipeline"  the MSA/template fields are OMITTED entirely
                   -> run WITHOUT --norun_data_pipeline, so AF3 runs its own search and fills them.
                      This is simply "let AF3 do what it normally does".

Only chain A (the antigen) is ever involved here, so there is no risk of accidentally giving the
de novo binder an MSA -- that part of the convention is correct and is preserved downstream.

Each job carries several model seeds so a single unlucky draw cannot decide the answer.

Usage
-----
    python3 scripts/emit_antigen_jsons.py --variants inputs/panel6.fasta \\
        --out_dir 05_af3/inputs --seeds 1 2 3
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
_ID_CLEAN = re.compile(r"[^a-z0-9]+")
RECIPES = ("current", "pipeline")


def sanitize_id(raw: str) -> str:
    s = _ID_CLEAN.sub("-", raw.strip().lower()).strip("-")
    if not s:
        raise ValueError(f"id {raw!r} sanitizes to empty")
    return s


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:].strip()
            seqs[cur] = ""
        elif cur is not None:
            seqs[cur] += line
    out = {}
    for k, v in seqs.items():
        s = "".join(v.split()).upper()
        bad = sorted(set(s) - VALID_AA)
        if not s or bad:
            sys.exit(f"{path}: record {k!r} has {'non-standard residues ' + str(bad) if bad else 'no sequence'}")
        out[k] = s
    if not out:
        sys.exit(f"{path}: no records")
    return out


def build_job(name: str, seq: str, recipe: str, seeds: list[int]) -> dict:
    protein: dict = {"id": "A", "sequence": seq}
    if recipe == "current":
        # the pinned convention: a "MSA" that is just the query, and no templates
        msa = f">query\n{seq}"
        protein |= {"unpairedMsa": msa, "pairedMsa": msa, "templates": []}
    # recipe "pipeline": leave the fields out so AF3's own data pipeline fills them
    return {
        "name": name,
        "modelSeeds": seeds,
        "sequences": [{"protein": protein}],
        "dialect": "alphafold3",
        "version": 1,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", required=True, type=Path)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--recipes", nargs="+", default=list(RECIPES), choices=RECIPES)
    args = ap.parse_args()

    variants = read_fasta(args.variants)
    log.info("%d variants from %s", len(variants), args.variants)

    seen: dict[str, str] = {}
    n = 0
    for recipe in args.recipes:
        out = args.out_dir / recipe
        out.mkdir(parents=True, exist_ok=True)
        for vid, seq in variants.items():
            # recipe stays in the job name, so the two runs can never overwrite each other's output
            name = f"{sanitize_id(vid)}__{recipe}"
            if name in seen:
                sys.exit(f"job-name collision {name!r}")
            seen[name] = vid
            (out / f"{name}.json").write_text(
                json.dumps(build_job(name, seq, recipe, args.seeds), indent=2) + "\n")
            n += 1
        log.info("  %-8s -> %s (%d jobs, seeds %s)", recipe, out, len(variants), args.seeds)

    log.info("wrote %d AF3 jobs total", n)
    log.info("lengths: %s", ", ".join(f"{k}={len(v)}" for k, v in variants.items()))


if __name__ == "__main__":
    main()
