# PfEMP1 variant panel — the breadth target set

The AF3 breadth screen folds every LX design against this panel and ranks by how many
variants it binds (ipTM > 0.85). The panel defines what "broad" means here, so it is a
primary scientific input — committed, not regenerated.

## Source

`CIDR_panels.xlsx` (committed, from John, 2026-06-30) — one row per CIDR variant, columns:

| column | members | meaning |
|---|---|---|
| `panel42 (CHM paper)` | **42** | the breadth panel (John's last-round metric) |
| `panel30 (Luminex data)` | 28 | Luminex set (header says 30; 28 non-NA rows) |
| `panel6 (at Tgen for PepSeq)` | 6 | the 6 variants physically at Tgen for the PepSeq assay |
| `sequence` | 50/50 | the antigen sequence (full CIDR domain, ~247–349 aa) |

A variant is in a panel iff its cell in that column is non-NA. The three panels are nested
subsets of the 50 rows. panel42 spans 13 CIDR subclasses (CIDRα1.1→α1.8, α3.1, α3.5); note
only 7 are CIDRα1.4 (the 8VDL/EPCR class the designs target) — "breadth" is measured across
EPCR- and non-EPCR-binding CIDR classes alike.

## Build the FASTAs (don't hand-edit)

```bash
cd pfemp1/af3_breadth
# the 42-panel -> the file the pipeline reads
python3 scripts/panel_xlsx_to_fasta.py --xlsx ../data/variants/CIDR_panels.xlsx \
    --panel 42 --out inputs/variants/panel.fasta              # 42 records
# all three for reference (panel42/30/6.fasta here in data/variants/)
python3 scripts/panel_xlsx_to_fasta.py --xlsx ../data/variants/CIDR_panels.xlsx \
    --panel all --out panel.fasta
```

FASTA ids are the panel-column cell value sanitized to `[a-z0-9-]` (e.g.
`CIDRa1.1:2110-3_2110` → `cidra1-1-2110-3-2110`); the converter errors on any id collision.
Requires `openpyxl`. `panel.example.fasta` (the single 8VDL fragment) is only for local
smoke-testing.
