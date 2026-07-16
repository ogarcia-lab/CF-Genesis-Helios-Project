#!/usr/bin/env python3
"""
hotspot_contact_screen.py -- does each minibinder actually touch the conserved epitope?

For every AF3 fold (chain A = variant antigen, chain B = minibinder) we measure how close the binder
gets to each residue of the 651-670 EPCR epitope, using the per-variant residue numbers from
build_hotspot_map.py. This is a sharper "binds the right place" signal than the global ipTM: ipTM
says "binds somewhere", this says "engages the site we care about".

Per fold we compute, for each of the 20 epitope positions present in that variant's chain A, the
minimum heavy-atom distance from the minibinder (chain B) to that residue. Then:
    n_epi_contact       # epitope residues within --contact A of the binder
    n_core_contact      # of the 3 core hotspots (F655/F656/E666) contacted
    n_cons_core_contact # core hotspots that are BOTH conserved in this variant AND contacted
                        #   (the strongest "engages the real conserved hotspot" signal)
    min_dist_epi        closest approach to any epitope residue
plus the per-position min distances (d_651..d_670) so the contact threshold can be changed later
without re-reading 222k structures.

Parallel across cores; resumable (skips pred_ids already in --out); optional --start/--count to shard
across array tasks. Reads only chain B + the ~20 epitope residues of chain A from each CIF.

Usage
-----
    python3 scripts/hotspot_contact_screen.py \\
        --af3_out_dir 05_af3/outputs --manifest 05_af3/inputs_manifest.csv \\
        --hotspot_map inputs/hotspot_map.csv --out 08_hotspot/contacts_long.csv \\
        --contact 4.5 --threads 16
"""

from __future__ import annotations

import argparse
import csv
import logging
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                    stream=sys.stdout)
log = logging.getLogger(__name__)

EPITOPE_LABELS = list(range(651, 671))     # 8VDL 651-670
CORE = {655, 656, 666}
SEP = "__"


def parse_two_chains(cif_path: Path, epi_resids: set[int], a_chain="A", b_chain="B"):
    """One pass over the mmCIF. Returns (epitope_atoms, binder_atoms):
       epitope_atoms: {auth_seq_id -> [(x,y,z), ...]} for chain A residues in epi_resids
       binder_atoms:  [(x,y,z), ...] all heavy atoms of chain B.
    Hydrogens skipped. Column indices are read from the _atom_site loop header."""
    cols = {}
    in_loop = in_data = False
    epi = {}
    binder = []
    with open(cif_path) as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                if not in_loop:
                    in_loop, cols = True, {}
                cols[line.strip().split(".", 1)[1].split()[0]] = len(cols)
                continue
            if in_loop and not in_data:
                if not line.strip() or line.startswith("#"):
                    continue
                in_data = True
            if in_data:
                if line.startswith("#") or line.startswith("_") or line.startswith("loop_"):
                    break
                f = line.split()
                if len(f) <= cols.get("Cartn_z", 0):
                    continue
                if f[cols["group_PDB"]] not in ("ATOM", "HETATM"):
                    continue
                if "type_symbol" in cols and f[cols["type_symbol"]] == "H":
                    continue
                cid = f[cols["auth_asym_id"]] if "auth_asym_id" in cols else f[cols["label_asym_id"]]
                xyz = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]), float(f[cols["Cartn_z"]]))
                if cid == b_chain:
                    binder.append(xyz)
                elif cid == a_chain:
                    rid_s = f[cols["auth_seq_id"]] if "auth_seq_id" in cols else f[cols["label_seq_id"]]
                    try:
                        rid = int(rid_s)
                    except ValueError:
                        continue
                    if rid in epi_resids:
                        epi.setdefault(rid, []).append(xyz)
    return epi, binder


def min_dist(res_atoms, binder):
    """Min distance between a residue's atoms and any binder atom (brute force; both are small)."""
    best = math.inf
    for (x1, y1, z1) in res_atoms:
        for (x2, y2, z2) in binder:
            d = (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
            if d < best:
                best = d
    return math.sqrt(best) if best < math.inf else float("nan")


# worker globals (set per process)
_AF3 = _MAP = None
_CONTACT = 4.5


def _init(af3_dir, hmap, contact):
    global _AF3, _MAP, _CONTACT
    _AF3, _MAP, _CONTACT = Path(af3_dir), hmap, contact


def _one(task):
    pred_id, binder_id, variant_id = task
    vmap = _MAP.get(variant_id)
    if not vmap:
        return {"pred_id": pred_id, "binder_id": binder_id, "variant_id": variant_id, "status": "no_map"}
    resid_of = {lab: r for lab, (r, _id) in vmap.items() if r is not None}
    conserved = {lab for lab, (r, idd) in vmap.items() if r is not None and idd}
    epi_resids = set(resid_of.values())
    fold = _AF3 / pred_id
    cifs = sorted(fold.glob("*_model.cif")) or sorted(fold.glob("*.cif"))
    if not cifs:
        return {"pred_id": pred_id, "binder_id": binder_id, "variant_id": variant_id, "status": "no_cif"}
    epi_atoms, binder = parse_two_chains(cifs[0], epi_resids)
    if not binder:
        return {"pred_id": pred_id, "binder_id": binder_id, "variant_id": variant_id, "status": "no_binder"}
    row = {"pred_id": pred_id, "binder_id": binder_id, "variant_id": variant_id, "status": "ok"}
    dists = {}
    for lab in EPITOPE_LABELS:
        r = resid_of.get(lab)
        d = min_dist(epi_atoms[r], binder) if (r is not None and r in epi_atoms) else float("nan")
        dists[lab] = d
        row[f"d_{lab}"] = round(d, 2) if d == d else "NA"
    ok = [lab for lab in EPITOPE_LABELS if dists[lab] == dists[lab]]
    contact = [lab for lab in ok if dists[lab] <= _CONTACT]
    row["n_epi_mapped"] = len(ok)
    row["n_epi_contact"] = len(contact)
    row["n_core_contact"] = sum(1 for lab in contact if lab in CORE)
    row["n_cons_core_contact"] = sum(1 for lab in contact if lab in CORE and lab in conserved)
    row["min_dist_epi"] = round(min((dists[lab] for lab in ok), default=float("nan")), 2) if ok else "NA"
    return row


def load_map(path: Path):
    m = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            vid = r["variant_id"]; lab = int(r["epitope_label"])
            resid = None if r["var_resid"] in ("NA", "") else int(r["var_resid"])
            m.setdefault(vid, {})[lab] = (resid, r["identical"] == "1")
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--af3_out_dir", required=True, type=Path)
    ap.add_argument("--manifest", required=True, type=Path, help="pred_id,binder_id,variant_id")
    ap.add_argument("--hotspot_map", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--contact", type=float, default=4.5, help="contact distance (A, heavy-atom)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--count", type=int, default=0, help="0 = to end (shard the manifest)")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    hmap = load_map(args.hotspot_map)
    # manifest is the pred_id -> (binder, variant) lookup, but it lists ALL pairs; only a fraction
    # have folds on disk. So enumerate the ACTUAL fold dirs and look each up (falling back to the
    # dir-name split), instead of walking 900k manifest rows that are mostly missing.
    man = {}
    with open(args.manifest, newline="") as fh:
        for r in csv.DictReader(fh):
            man[r["pred_id"]] = (r["binder_id"], r["variant_id"])
    tasks = []
    with __import__("os").scandir(args.af3_out_dir) as it:
        for e in it:
            if not e.is_dir() or SEP not in e.name:
                continue
            bv = man.get(e.name)
            if bv is None:
                b, v = e.name.split(SEP, 1)     # fallback: pred_id == binder__variant
            else:
                b, v = bv
            tasks.append((e.name, b, v))
    tasks.sort()                                # deterministic order for --start/--count sharding
    log.info("found %d fold dirs on disk", len(tasks))
    end = len(tasks) if args.count == 0 else min(len(tasks), args.start + args.count)
    tasks = tasks[args.start:end]
    if args.limit:
        tasks = tasks[:args.limit]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if args.out.exists():
        with open(args.out, newline="") as fh:
            done = {r["pred_id"] for r in csv.DictReader(fh)}
        tasks = [t for t in tasks if t[0] not in done]
    log.info("hotspot contact screen: %d folds to do (%d already done), contact=%.1f A, %d workers",
             len(tasks), len(done), args.contact, args.threads)

    fields = (["pred_id", "binder_id", "variant_id", "status", "n_epi_mapped", "n_epi_contact",
               "n_core_contact", "n_cons_core_contact", "min_dist_epi"] + [f"d_{l}" for l in EPITOPE_LABELS])
    new_file = not args.out.exists()
    with open(args.out, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        if new_file:
            w.writeheader()
        n = 0
        with ProcessPoolExecutor(max_workers=args.threads,
                                 initializer=_init, initargs=(args.af3_out_dir, hmap, args.contact)) as ex:
            for row in ex.map(_one, tasks, chunksize=200):
                w.writerow(row); n += 1
                if n % 5000 == 0:
                    fh.flush(); log.info("  %d/%d folds", n, len(tasks))
    log.info("done: %d folds -> %s", n, args.out)


if __name__ == "__main__":
    main()
