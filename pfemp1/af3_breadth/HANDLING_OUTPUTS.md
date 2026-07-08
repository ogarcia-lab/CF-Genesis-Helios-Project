# Handling the AF3 breadth-screen outputs (read me before you `scp` anything)

*Note for Olivia — how the prediction data is stored, and how to work with it without
drowning your laptop.*

## Where it lives

The predictions are on **Gemini**, in the Altin-lab workspace (not in git — far too big):

```
/tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/
├── outputs/                     <- one folder per (binder, variant) fold
│   ├── <binderUUID>__<variantID>/
│   ├── <binderUUID>__<variantID>/
│   └── ...
└── inputs_manifest.csv          <- maps each folder name -> binder_id, variant_id
```

Each subfolder is **one AlphaFold3 prediction of one minibinder against one variant**. The folder
name is `pred_id = <binder_uuid>__<variant_id>` (note the **double underscore**), e.g.

```
f2255063-738d-44a9-a4ce-4d2bf937552d__cidra1-1-it4var06-it4
```

= binder `f2255063-…` folded against variant `cidra1-1-it4var06-it4`. `inputs_manifest.csv` is the
key that ties every folder back to its binder and variant.

## What's inside one prediction folder

Standard AF3 output. The two files that matter for us:

- **`*_summary_confidences.json`** — the scalar scores. This is where the **ipTM** (our breadth
  metric), pTM, `chain_pair_iptm`, `chain_pair_pae_min`, clash flag, etc. live. `extract_iptm.py`
  reads *only* this file from each folder.
- **`*_model.cif`** — the predicted 3D structure of the complex (open in PyMOL/ChimeraX/VMD).

Also present (larger, rarely needed for the breadth analysis): the full per-residue confidences
file (PAE matrix, per-residue pLDDT) and a copy of the input JSON. `[verify]` exact auxiliary
filenames against a real folder — `ls` one and you'll see them.

## Scale — this is why you don't download it all

- One prediction folder = a handful of files, a few MB.
- The full screen is **21,759 binders × 42 variants = 913,878 folds**. It's currently **parked at
  ~2,200 of 9,139 batches (~220,000 folds done)**.
- So `outputs/` is already **hundreds of thousands of folders / millions of small files /
  hundreds of GB**, and will roughly 4× if the screen is resumed to completion.

Pulling that to a laptop would take forever, fill your disk, and you'd never open 99.99% of it.
**Don't.** The many-small-files metadata cost alone makes a bulk `scp`/`rsync` painful.

## The workflow: heavy read on Gemini, small tables come home

The analysis scripts are built exactly for this — they **collapse the whole tree into one small
CSV** on Gemini, and *that* is what you bring to your laptop to plot and explore.

**1. Grab a handful of folders locally for a smoke test** (develop/debug your script on ~10, not
1M). Transfers to/from your laptop go through the ssh data mover **`gemini-data1`**:

```bash
# from your laptop — copy a few named prediction folders
mkdir -p sample_outputs
scp -r 'bneff@gemini-data1.rc.tgen.org:/tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs/f2255063-738d-44a9-a4ce-4d2bf937552d__cidra1-1-it4var06-it4' sample_outputs/
# (repeat for a few more folder names from `ls outputs/ | head`)
```

Run `extract_iptm.py`/`summarize_breadth.py` against `sample_outputs/` to confirm your pipeline
works before touching the full set.

**2. Run the real analysis ON Gemini**, over the full `outputs/` tree. It walks the folders and
writes one compact table:

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/pfemp1/af3_breadth

# reads every folder's summary json -> one row per (binder, variant) in iptm_long.csv
python3 scripts/extract_iptm.py \
    --af3_out_dir 05_af3/outputs \
    --manifest    05_af3/inputs_manifest.csv \
    --out         06_metrics/iptm_long.csv

# breadth ranking (how many of the 42 variants each binder binds at ipTM > 0.85)
python3 scripts/summarize_breadth.py \
    --long       06_metrics/iptm_long.csv \
    --out_prefix 06_metrics/breadth \
    --threshold  0.85
```

Because this stats hundreds of thousands of folders, run it on a **compute node**, not the login
node — grab one interactively first:

```bash
salloc --partition=overflow --ntasks=1 --cpus-per-task=4 --mem=16G --time=4:00:00
# ...then run the python above on the node you land on
```

**3. Bring home only the small derived tables** (kilobytes–megabytes, not GB) and analyze/plot
those locally:

```bash
# from your laptop
scp 'bneff@gemini-data1.rc.tgen.org:/tgen_labs/.../pfemp1/af3_breadth/06_metrics/*.csv' .
```

`iptm_long.csv` (one row per fold), `breadth_ranking.csv` (one row per binder, sorted broad-first),
and `breadth_matrix.csv` (binder × variant ipTM grid — the heatmap) are all you need for the
selection analysis and figures. The structures (`.cif`) stay on Gemini; pull an *individual* one
only when you want to actually look at a specific complex.

## Rules of thumb

- **Big data stays on Gemini. Small CSVs travel.** Never sync `outputs/` wholesale.
- **`gemini-data1`** (ssh) for laptop ↔ cluster transfers; the **`data-mover`** Slurm partition
  (`gemini-data2`) for bulk *cluster-internal* moves (see `hpc/move_outputs.sbatch`).
- **`inputs_manifest.csv` is the Rosetta stone** — always join folder names back through it to get
  binder/variant identities.
- If you're unsure whether a fold finished, its folder has a `*_summary_confidences.json`;
  `extract_iptm.py` marks anything missing so you can see coverage at a glance.
