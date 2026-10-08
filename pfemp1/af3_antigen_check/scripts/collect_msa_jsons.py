#!/usr/bin/env python3
"""
collect_msa_jsons.py -- turn stage 1's MSA-search output into stage 2's fold inputs.

AF3's data pipeline writes <msa_dir>/<name>/<name>_data.json: the original job with `unpairedMsa`,
`pairedMsa` and `templates` now filled in. Those enriched JSONs are exactly what stage 2 needs, so
this mostly copies them -- but it also does the check that decides whether the experiment is even
interpretable:

    HOW MANY SEQUENCES DID THE SEARCH ACTUALLY FIND?

If the MSA comes back with one sequence (just the query), the pipeline found no homologs, and a
flat pLDDT in stage 2 would mean "there was nothing to find", not "the MSA does not help". Those
are completely different conclusions, so the count is printed per variant and a depth of 1 is
called out loudly rather than passed silently downstream.

Also restores the model seeds, since what matters downstream is that both arms fold the same
sequences with the same seeds and differ only in MSA content.

Usage
-----
    python3 scripts/collect_msa_jsons.py \\
        --msa_dir 05_af3/msa --out_dir 05_af3/inputs/pipeline_msa --seeds 1 2 3
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)


def msa_depth(msa: str | None) -> int:
    """Number of sequences in an A3M/FASTA-style MSA string."""
    return msa.count(">") if msa else 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--msa_dir", required=True, type=Path)
    ap.add_argument("--out_dir", required=True, type=Path)
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    args = ap.parse_args()

    found = sorted(args.msa_dir.rglob("*_data.json"))
    if not found:
        sys.exit(f"{args.msa_dir}: no *_data.json -- did stage 1 (msa_search.sbatch) finish?")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    shallow, n = [], 0

    for src in found:
        job = json.loads(src.read_text())
        job["modelSeeds"] = args.seeds
        # job names must not collide with the control arm's outputs
        job["name"] = job["name"].replace("__pipeline", "__pipeline-msa")

        for entry in job.get("sequences", []):
            prot = entry.get("protein")
            if not prot:
                continue
            d = msa_depth(prot.get("unpairedMsa"))
            t = len(prot.get("templates") or [])
            flag = "  <- ONLY THE QUERY: no homologs found" if d <= 1 else ""
            log.info("  %-34s MSA depth %6d   templates %d%s", job["name"], d, t, flag)
            if d <= 1:
                shallow.append(job["name"])

        (args.out_dir / f"{job['name']}.json").write_text(json.dumps(job, indent=2) + "\n")
        n += 1

    log.info("wrote %d enriched JSONs to %s (seeds %s)", n, args.out_dir, args.seeds)

    if shallow:
        log.warning("")
        log.warning("%d/%d variants have an MSA depth of 1 -- the search found no homologs for them.",
                    len(shallow), n)
        log.warning("For those, stage 2 is NOT a test of 'does an MSA help': there is no MSA.")
        log.warning("Affected: %s", ", ".join(shallow))
    else:
        log.info("all variants have real MSA depth -- stage 2 is a meaningful comparison")


if __name__ == "__main__":
    main()
