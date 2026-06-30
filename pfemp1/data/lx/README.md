# Latent-X design dump — provenance

**File:** `LX_20260626.csv.zip` (77 MB zip → 176 MB CSV, 484,106 design rows). **Gitignored**
(too large + raw upstream data); the canonical copy lives with John / on `/tgen_labs`. This
README is the committed record so the screen is reproducible without the raw file in git.

**Source:** Latent-X (LX) generations against PfEMP1/EPCR, sent by John (Slack, 2026-06-26).
~500,000 total generations; **21,759 pass LX's own filters** (`passes == TRUE`). Of those,
~10,000 are to be selected for the DP4 PepSeq array; the selection metric (last round's, which
worked) is **how many of the 42 CIDR variants give AF3 ipTM > 0.85** per design.

**Columns:** `batch_uuid, uuid, binder_file, sequence, passes, plddt, ipae, pae, rmsd,
plddt_binder, iptm, target, hotspots`.
- `uuid` — unique design id (→ `binder_id` downstream).
- `sequence` — the binder sequence (all passing designs are **103 aa**). Used directly; no
  PDB extraction needed.
- `passes` — LX filter flag (TRUE/FALSE).
- `iptm` — LX's own value; **empty in this dump**. The breadth screen computes ipTM itself.
- `target` / `hotspots` — LX's target + hotspots: `{"A": ["188","189","199"]}` (468,735 rows)
  and `{"A": ["188","189"]}` (15,371 rows). NB this `A:188/189/199` numbering is the LX target
  structure's own scheme — distinct from 8VDL chain C `655/656/666` and BindCraft chain A
  `81/82/92` (see manuscript Methods §Target). It does not affect the breadth screen, which
  folds each design against the 42-variant panel rather than LX's target.

## Regenerate the screened binder list

`pfemp1/af3_breadth/inputs/binders.csv` (the 21,759 passing designs, committed) is produced
from this dump by:

```bash
cd pfemp1/af3_breadth
python3 scripts/lx_to_binders_csv.py --lx ../data/lx/LX_20260626.csv.zip --out inputs/binders.csv
# -> 484,106 total; kept 21,759 (passes==TRUE)
```
