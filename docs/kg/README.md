# Helios minibinder map

Open [`index.html`](index.html) in a browser — it's a single self-contained file (no CDN, no
build step, works from `file://` in a fresh clone).

It's the campaign as a dependency graph: 19 nodes from the 8VDL crystal structure through
Latent-X generation, the AF3 breadth and hotspot-contact screens, DP4 selection, the PepSeq
array, John's v2 reanalysis, and the staged 228-fold characterization of the 38 call-outs.
Clicking a node dims everything it doesn't touch, so you can read one chain of provenance at a
time. Every node cites a file or a command in this repo.

**Why this exists in the repo rather than as a chat artifact:** a fresh session can load this
file. It is for orienting fast — what rests on what, and which links are load-bearing.

**Where to start:** the three nodes carrying the most weight right now are *v1 analysis* (the
Fc/protein-G confound, and why none of its seven broad binders survived), *panel6 conservation*
(the core F655/F656/E666 motif is 0/3 conserved in CIDRα1.1), and *What does 'broad' mean?* (the
question the staged run decides).

**Relationship to the manuscript.** `manuscript/main.pdf` is the chronological record and stays
authoritative — run log for history, Methods for current state. This graph is the same material
arranged by dependency instead of by date, and it is deliberately lossy: it carries the shape and
the load-bearing numbers, not the full derivation.

## Maintaining it

Hand-maintained, not generated. The content lives in the `NODES` and `EDGES` arrays at the bottom
of `index.html`; node positions are a `col`/`row` grid, laid out automatically. When a stage
changes, edit the node in the same commit as the change — the same discipline as appending a run
log entry.

Checks worth re-running after an edit (they caught a clipped column and would catch a typo'd
edge):

```bash
# JS syntax
python3 - <<'PY'
import re; h=open('docs/kg/index.html').read()
open('/tmp/kg.js','w').write(re.findall(r'<script>(.*?)</script>', h, re.S)[-1])
PY
node --check /tmp/kg.js
```

Then, in a browser console on the page: no two nodes share a `col,row`; `maxX/maxY` stay inside
the `viewBox`; every `EDGES` endpoint is a real node id; no node is an orphan; and every node has
at least one `files` citation — all five were asserted when the file was written (2026-10-07,
19 nodes / 27 edges / 36 cited paths, all present).
