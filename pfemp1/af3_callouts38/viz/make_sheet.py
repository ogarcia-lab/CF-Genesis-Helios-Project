#!/usr/bin/env python3
"""
make_sheet.py -- emit the ImageMagick montage commands for the 38-monomer contact sheet.

Kept separate from render_all.sh because the panel ORDER and the labels are data-driven: designs
are grouped by their assay status and sorted within group by on-target ipTM, and each label carries
ipTM / core-hotspot contacts / binder pLDDT. Writing that as a generated script (rather than a hand
-written montage line) keeps the figure regenerable when the metrics change.

Tiles get an explicit 300x300 geometry: montage wraps a -label to the IMAGE width, not the tile, so
without a fixed tile size the two-line labels overlap their neighbours.

Reads env: RUN_DIR (the af3_callouts38 run dir), IN_DIR (staged outputs), WORK, FONT.
Writes the shell script to stdout.
"""
import csv, os

R, I = os.environ["RUN_DIR"], os.environ["IN_DIR"]
FONT = os.environ["FONT"]

meta = {r["binder_id"]: r for r in csv.DictReader(open(f"{R}/inputs/binder_meta.csv"))}
pl = {r["binder_id"]: r["binder_plddt"]
      for r in csv.DictReader(open(f"{I}/07_binders/extracted_index.csv"))}
ipt = {r["binder_id"]: r["iptm_AB"] for r in csv.DictReader(open(f"{R}/06_metrics/iptm_long.csv"))
       if r["variant_id"] == "cidra1-4-hb3var03-hb3"}
hc = {r["binder_id"]: r for r in csv.DictReader(open(f"{R}/06_metrics/hotspot_contacts.csv"))
      if r["variant_id"] == "cidra1-4-hb3var03-hb3"}

GROUPS = [("breadth_CIDRa1.4+>=3of5",
           "breadth (18)  -  called in CIDRa1.4 AND >=3 of the other 5", 6),
          ("topFC_CIDRa1.4", "top fold-change, CIDRa1.4 (10)", 6),
          ("topFC_CIDRa1.1", "top fold-change, CIDRa1.1 (10)", 6)]

print("set -e")
for gi, (g, title, cols) in enumerate(GROUPS):
    ids = sorted([b for b in meta if meta[b]["status"] == g],
                 key=lambda b: -float(ipt[b.lower().replace("_", "-")]))
    args = []
    for b in ids:
        s = b.lower().replace("_", "-")
        args.append(f'-label "{b}\\nipTM {float(ipt[s]):.2f}   core {hc[s]["n_core_contact"]}/3   '
                    f'pLDDT {float(pl[s]):.0f}" mono/{s}.png')
    print(f'montage -font "{FONT}" -pointsize 17 -background white -fill black \\\n  '
          + " \\\n  ".join(args) + f" \\\n  -tile {cols}x -geometry 300x300+10+10 grp{gi}.png")
    print(f'magick grp{gi}.png -background white -splice 0x54 '
          f'-font "{FONT}" -pointsize 29 -fill black -annotate +12+37 "{title}" grp{gi}.png')
print("magick grp0.png grp1.png grp2.png -background white -gravity west -append sheet.png")
print("magick sheet.png -bordercolor white -border 26 sheet.png")
