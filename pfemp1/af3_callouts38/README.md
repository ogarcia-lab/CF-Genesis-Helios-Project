# AF3 structural characterization of the 38 CIDRα1.4 call-outs

Fold the **38 synthesis-order designs** from John's v2 PepSeq reanalysis against the **6
CIDR variants that were physically on the array** (`panel6`), then ask the question the
designs were built to answer: **does each binder actually land on the conserved 651–670
EPCR epitope** (`FDSFFFQVIYKFNEGEAKWN`, core hotspots F655/F656/E666)?

This is the same machinery as the sibling `../af3_breadth/` screen — `scripts/` and `hpc/`
here are **symlinks into it**, not copies, so there is one implementation of the emitter,
the sbatch runner and the contact screen. The only differences are scale and inputs:
38 × 6 = **228 folds** (vs ~914k), so no manifest-only self-emit trick is needed and the
whole thing is 3 array tasks.

```
inputs/binders.csv   (38)  ──┐
                             ├─► af3_array.sbatch (Gemini, gpu-v100, 3 tasks)
inputs/variants/panel.fasta  │       chain A = variant, chain B = binder
      (6, -> ../data/variants/panel6.fasta)
                                     └─► 05_af3/outputs/<binder>__<variant>/
                                                   │
                            extract_iptm.py ──────►│ 06_metrics/iptm_long.csv   (is it bound?)
                            hotspot_contact_screen.py ─► 06_metrics/hotspot_contacts.csv
                                                   │                  (is it bound HERE?)
                            extract_binder_chains.py ─► the binder monomers, for clustering
```

## Provenance of the 38

`../analysis_v2/` is John's v2 reanalysis package, which **supersedes the earlier one**: v1
baselined against no-protein wells, but the assay is protein-G beads and the CIDR wells carry
**Fc-tagged** CIDR, so Fc/protein-G binders scored as CIDR binders. v2 uses 50 QC'd non-CIDR
Fc-loaded channels as the matched baseline. **None of v1's seven "broad binders" survives.**
Read `../analysis_v2/README.md` — it is the authoritative method write-up.

The sets nest: **613 CIDRα1.4 binders** (Fisher p ≤ 2.12e-5 **and** log2FC ≥ 1.9, decoy FDR
0.02) ⊃ **38 call-outs** (this run) ⊃ **18 strict broad binders** (called in CIDRα1.4 **and**
positive in ≥3 of the other five). The 38 are three disjoint priority groups:

| `status` in `inputs/binder_meta.csv` | n | ranked by |
|---|---|---|
| `breadth_CIDRa1.4+>=3of5` | 18 | 2nd-highest fold change of the six |
| `topFC_CIDRa1.4` | 10 | CIDRα1.4 fold change |
| `topFC_CIDRa1.1` | 10 | CIDRα1.1 fold change |

Standout: `DP4_14464` — called in 5 of 6 variants, `lx_ipae` 0.379, median mAb fold change
only 2.2 (clean where the v1 broad binders were not). All 38 designs are 103 aa.

## The target, and why this one

`inputs/variants/panel.fasta` is a symlink to the committed `../data/variants/panel6.fasta`
(single source of truth; generated from `CIDR_panels.xlsx` by
`scripts/panel_xlsx_to_fasta.py --panel 6`, see `../data/variants/README.md`).

Three candidate CIDRα1.4 sequences were in play. Resolved from the data, not assumed:

- **`panel6` `cidra1-4-hb3var03-hb3` (252 aa) — this is the target.** Byte-identical to the
  `panel42` record of the same name, and the only one of the 42 panel variants carrying the
  exact 20-mer epitope, at **chain-A 184–203**.
- **The LatentX design target** is named in John's input table itself:
  `counts_annotated.csv` columns `target`/`lx_target` = `fold_pfemp1_epcr_model_0` for all
  20,930 PfEMP1 designs, with `lx_hotspots` = `{"A": ["188", "189", "199"]}` (a further 829
  on `fold_pfemp1_epcr_mod`, hotspots 188/189 only). In the panel6 record, positions
  188/189/199 are **F, F, E** — i.e. exactly Reyes' conserved core F655/F656/E666 under the
  **+467** offset to 8VDL chain-C numbering. So the LX design numbering *is* this record's
  numbering. `build_hotspot_map.py` independently places the epitope at 184–203 with core
  F188/F189/E199.
  `[verify]` Full 252-aa sequence identity of `fold_pfemp1_epcr_model_0` to this record is
  not confirmed — that file is not in this repo; the 3-of-3 positional match is the evidence.
- **8VDL chain C is *not* a usable target sequence** — the deposit models only **76 of 252
  residues** (575–709, with gaps 591–613, 628–647, 681–696). It stays what it has always
  been: the structural reference `build_hotspot_map.py` transfers numbering *from*.

Mind the two numberings (see the repo `CLAUDE.md`): 8VDL/VMD artifacts use chain-C 651–670
(and chain-A 80/81/92); this run and the LX designs use the full-domain 1-based numbering,
epitope 184–203, core 188/189/199.

## Epitope conservation across panel6 — read this before interpreting breadth

`inputs/hotspot_map.csv`, from `build_hotspot_map.py --ref cidra1-4-hb3var03-hb3`. All six
variants map the 20-mer window 20/20, but the **core** hotspots do not survive everywhere:

| variant | identical / 20 | core 3 | F655 | F656 | E666 |
|---|---|---|---|---|---|
| `cidra1-4-hb3var03-hb3` | 20 | **3/3** | F188 | F189 | E199 |
| `cidra1-7-1965-8-1965` | 13 | **3/3** | F188 | F189 | E199 |
| `cidra1-5a-1965-2-1965` | 12 | **3/3** | F188 | F189 | E199 |
| `cidra1-6b-ga018-ers010570` | 12 | **3/3** | F187 | F188 | E198 |
| `cidra1-8a-ga026-ers010178` | 9 | 1/3 | Y188 | F189 | **K**200 |
| `cidra1-1-2110-3-2110` | 9 | **0/3** | **L**189 | **Y**190 | **K**201 |

This sharpens the run into a real test. CIDRα1.1 preserves **none** of the three core
hotspots — yet 10 of the 38 call-outs were picked precisely on CIDRα1.1 fold change. Those
ten therefore *cannot* be reading the conserved core the designs were aimed at; either they
engage the window's other 9 conserved positions, or they bind elsewhere on the domain. The
contact screen distinguishes these, and the answer decides whether "breadth" here means
*conserved-hotspot* breadth or something looser.

## Conventions (inherited, unchanged — must match `../af3_breadth/README.md`)

Container `/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif`; models
`/ref_genomes/alphafold/alphafold3/models`; db `/ref_genomes/alphafold/alphafold3/`;
`--norun_data_pipeline --num_diffusion_samples 1`, seed 1; single-sequence MSA
(`unpairedMsa == pairedMsa`, no templates); `gpu-v100` with
`--flash_attention_implementation xla` + the XLA flag; `CHUNK_SIZE=100`; `_DONE`/CIF resume
makes the array safe to resubmit; `pred_id = "<binder_id>__<variant_id>"`, lowercased.

## How this was staged (every input regenerable)

```bash
cd pfemp1/af3_callouts38

# the 38 designs -> binders.csv (+ the status/metric sidecar), with cross-file validation
python3 scripts/callouts_to_binders_csv.py \
    --to_order ../analysis_v2/results/toOrder.csv \
    --callouts ../analysis_v2/results/callouts_38.csv \
    --out      inputs/binders.csv \
    --out_meta inputs/binder_meta.csv

# the target panel: symlink to the committed panel6 (NOT a copy -- no drift)
ln -s ../../../data/variants/panel6.fasta inputs/variants/panel.fasta

# where the 651-670 epitope sits in each of the 6 variants' own numbering
python3 scripts/build_hotspot_map.py \
    --panel inputs/variants/panel.fasta \
    --ref   cidra1-4-hb3var03-hb3 \
    --out   inputs/hotspot_map.csv
```

## Run (on Gemini — staged here, submitted there)

```bash
git pull && cd pfemp1/af3_callouts38 && mkdir -p logs

# 1. the pred_id -> binder/variant map that extract_iptm.py reads back (228 rows, no JSONs)
python3 scripts/emit_af3_jsons.py \
    --binders  inputs/binders.csv \
    --variants inputs/variants/panel.fasta \
    --manifest 05_af3/inputs_manifest.csv --manifest-only

# 2. fold. 228 pairs / CHUNK_SIZE 100 = 3 tasks; each self-emits its own slice.
sbatch --job-name af3_callouts38 --array=1-3 hpc/af3_array.sbatch $(pwd)
```

Then, once the folds land:

```bash
# is it bound?
python3 scripts/extract_iptm.py --af3_out_dir 05_af3/outputs \
    --manifest 05_af3/inputs_manifest.csv --out 06_metrics/iptm_long.csv

# is it bound HERE? -- min heavy-atom binder->epitope distance per fold
python3 scripts/hotspot_contact_screen.py --af3_out_dir 05_af3/outputs \
    --manifest 05_af3/inputs_manifest.csv --hotspot_map inputs/hotspot_map.csv \
    --out 06_metrics/hotspot_contacts.csv

# the binder monomers, for structural characterization / clustering of the 38.
# One structure per binder: chain B of its fold against --ref_variant (the default is already
# cidra1-4-hb3var03-hb3, the on-target variant); --strict_ref to refuse any fallback.
python3 scripts/extract_binder_chains.py --af3_out_dir 05_af3/outputs \
    --out_dir 07_binders --ref_variant cidra1-4-hb3var03-hb3 --strict_ref
```

`hotspot_contact_screen.py`'s contact cutoff defaults to **4.5 Å** heavy-atom
(`--contact`); that threshold is the one knob with scientific weight here, so it gets
recorded in the run log rather than left implicit.

Outputs stay on `/tgen_labs` and are gitignored — see `../af3_breadth/HANDLING_OUTPUTS.md`.
Only the small metric tables come home.
