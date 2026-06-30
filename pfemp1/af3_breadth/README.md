# AF3 cross-variant breadth screen

Fold every candidate **minibinder** against a **panel of PfEMP1 variants** with AlphaFold3,
read the **interface ipTM** for each pair, and rank designs by how *broadly* they bind —
the designs that hold up across many variants are the ones worth synthesizing for the wet
assay.

**First real run (LX → DP4 selection).** Inputs: the ~20,000 Latent-X designs that pass LX
filters (of ~500,000 generations) and the **42 CIDR variant panel**. The selection metric,
which worked last round, is **how many of the 42 variants have ipTM > 0.85** per design;
rank by that and take the top ~10,000 to fill DP4. That metric is exactly the `n_bound`
column of `breadth_ranking.csv` at `--threshold 0.85`, and `--select_top 10000` writes the
pick list. Scale: 20,000 × 42 ≈ **840,000 AF3 predictions** — the array runner batches 100
JSONs per task (~8,400 tasks), so confirm the GPU allocation before launching.

This is the breadth analog of the `run_pfemp1_scaffold` / episcaf AF3 step. Same container,
model dir, single-sequence `--norun_data_pipeline` convention, array+`_DONE` resume. The only
change: those folded the **monomer** (chain A) for refold RMSD; here we fold the **two-chain
complex** (variant + binder) and score the A:B interface.

At ~1M pairs there is **no upfront per-pair emit**: the only up-front step writes a slim
manifest (the pred_id→binder/variant map, ~1.5 s), and each Slurm array task then self-emits
*only its own 100 JSONs* by pair index and folds them. No million-file directory, no repeated
globbing of it — both of which would hammer the shared filesystem.

```
binders.csv  ──┐   manifest-only ─► 05_af3/inputs_manifest.csv  (pred_id map, read by step 4)
               ├─►
panel.fasta  ──┘   af3_array.sbatch (Gemini, v100): each task emits its 100 JSONs by index,
                                     folds them ─► 05_af3/outputs/<pair>/
                                                                      │
                                            extract_iptm.py ──► 06_metrics/iptm_long.csv
                                                                      │
                                         summarize_breadth.py ─► breadth_matrix.csv
                                                                  breadth_ranking.csv  ◄── decision
```

## Inputs you provide

- **`inputs/binders.csv`** — the designs to screen. Columns `binder_id,sequence` (one row per
  design) — e.g. the ~20,000 LX designs. If the designs arrive as PDBs, generate it with
  `scripts/pdb_to_binders_csv.py` (binder = chain B in the BindCraft outputs; check which chain
  LX writes).
- **`inputs/variants/panel.fasta`** — the variant panel = the **42 CIDR variants**. **One
  record per variant, each the full antigen sequence** (the PfEMP1 CIDR target). No chain
  labels and no binder in the FASTA — the emitter assigns **chain A = variant, chain B =
  binder** for every pair automatically. So `panel.fasta` is just 42 sequences; the binders
  come from `binders.csv`, and the pipeline takes the Cartesian product.

`*.example.*` files are placeholders (4 BindCraft binders × the 8VDL chain-C fragment) so the
chain can be smoke-tested locally; replace them with the real LX designs + 42-variant panel.

## Run

**Pull-and-go on Gemini** (once `binders.csv` + `panel.fasta` are in place):

```bash
git pull && cd pfemp1/af3_breadth
./submit_breadth.sh         # emits the JSONs, prints the throttled sbatch line
./submit_breadth.sh --go    # ...and submits it. Then just wait.
```

`submit_breadth.sh` wraps steps 1–2 below (emit → sbatch with the `%50` throttle); knobs
via env (`THROTTLE`, `SEED`). The manual stages, for reference:

```bash
# 0. designs -> binders.csv
#    LX dump (this run): filter passes==TRUE, uuid+sequence (21,759 designs)
python3 scripts/lx_to_binders_csv.py --lx ../data/lx/LX_20260626.csv.zip --out inputs/binders.csv
#    or designs-as-PDBs (e.g. BindCraft, binder = chain B):
# python3 scripts/pdb_to_binders_csv.py \
#     --pdb_glob '../../bindcraft_8vdl_example/*.pdb' --chain B --out inputs/binders.csv

# 0b. variant panel -> panel.fasta (the 42 CIDR variants, from CIDR_panels.xlsx)
python3 scripts/panel_xlsx_to_fasta.py --xlsx ../data/variants/CIDR_panels.xlsx \
    --panel 42 --out inputs/variants/panel.fasta

# 1. write the manifest (the pred_id -> binder/variant map; ~1.5 s for ~1M rows, no JSONs)
python3 scripts/emit_af3_jsons.py \
    --binders  inputs/binders.csv \
    --variants inputs/variants/panel.fasta \
    --manifest 05_af3/inputs_manifest.csv --manifest-only

# 2. fold on Gemini. Each array task self-emits ONLY its own 100 JSONs (by pair index) and
#    folds them -- no million-file pre-emit, no re-globbing a huge dir. %50 caps concurrency.
mkdir -p logs                       # Slurm opens -o logs/... before the job runs
NB=$(python3 -c "import csv;print(sum(1 for _ in csv.reader(open('inputs/binders.csv')))-1)")
NV=$(grep -c '^>' inputs/variants/panel.fasta)
N=$(( (NB*NV + 99) / 100 ))
sbatch --array=1-$N%50 hpc/af3_array.sbatch $(pwd)

# 3. collect interface ipTM into one long table  [local or cluster]
python3 scripts/extract_iptm.py \
    --af3_out_dir 05_af3/outputs \
    --manifest    05_af3/inputs_manifest.csv \
    --out         06_metrics/iptm_long.csv

# 4. pivot to a binder x variant matrix + breadth ranking, and pick the DP4 list
python3 scripts/summarize_breadth.py \
    --long       06_metrics/iptm_long.csv \
    --out_prefix 06_metrics/breadth \
    --threshold  0.85 \      # "bound" = ipTM > this (last round's 42-CIDR metric)
    --select_top 10000       # writes breadth_selected.csv = the DP4 pick list
```

## Output → decision

- **`breadth_ranking.csv`** — one row per binder, sorted broad-first by
  `(n_bound, min_iptm)`. `n_bound` = variants with ipTM ≥ threshold (the "# of 42 CIDR
  variants > 0.85" metric); `min_iptm` = worst-case variant (the conservative breadth floor);
  `worst_variant` = where it's weakest.
- **`breadth_selected.csv`** — the top-`--select_top` binders = the DP4 pick list.
- **`breadth_matrix.csv`** — binder rows × variant columns of raw ipTM, for the heatmap.

A binder that clears threshold on **many** variants with a **high min ipTM** is a broad
candidate; one that's excellent on a couple variants but blind to the rest is not. The
threshold (0.85) is the one knob with real scientific weight — it's last round's value; revisit
it against this round's score distribution before committing the DP4 list.

## Conventions (pinned, must match upstream)

- Container `/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif`,
  models `/ref_genomes/alphafold/alphafold3/models`, db `/ref_genomes/alphafold/alphafold3/`.
- `--norun_data_pipeline --num_diffusion_samples 1`, single model seed (1).
- Single-sequence MSA (`unpairedMsa == pairedMsa == ">query\n<seq>"`, no templates): no DB
  search, deterministic. Decision on file: acceptable for de novo binders (no homologs) and
  keeps every variant scored identically; revisit if antigen-side MSA is ever wanted.
- gpu-v100 (needs the XLA flag + `--flash_attention_implementation xla`); CHUNK_SIZE=100;
  `_DONE` flag makes the array safe to resubmit.
- `pred_id = "<binder_id>__<variant_id>"`, lowercased (AF3 lowercases job names for output
  dirs). The manifest is the source of truth mapping pred_id back to the real ids.
