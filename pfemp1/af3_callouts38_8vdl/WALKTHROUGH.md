# Step-by-Step Walkthrough: AlphaFold3 Complex Prediction for the 38 Callout Minibinders

This walkthrough explains every input file, script, command-line flag, and quality check in `pfemp1/af3_callouts38_8vdl`. It is written so someone running AlphaFold3 on a cluster for the first time can follow what each step builds on disk and verify why each setting is necessary before moving forward.

## Why This Workflow Splits Search From Folding

AlphaFold3 predicts how a protein folds by reading its amino acid sequence alongside two kinds of reference data: a multiple sequence alignment of related proteins found across biology, and known experimental three-dimensional templates from the Protein Data Bank. When related natural sequences mutate two positions together across evolution, those positions usually touch each other inside the folded structure, giving AlphaFold3 strong distance clues.

Our two protein chains behave very differently with respect to those reference databases. The target antigen, `CIDRalpha1.4`, is a natural parasite domain with thousands of sequenced relatives across malaria strains, so evolutionary alignments strongly constrain how its helices pack. In contrast, our `103`-residue minibinders were designed computationally from scratch by Latent-X, so they have no evolutionary relatives in sequence databases and fold directly from their designed sequence without needing an alignment.

In our initial October 8 run (`pfemp1/af3_callouts38`), the flag `--norun_data_pipeline` told AlphaFold3 to skip its database search before any alignment had been collected for `CIDRalpha1.4`. Without evolutionary information, the synthetic minibinders still folded cleanly, whereas `CIDRalpha1.4` lost its three-dimensional fold and binding pocket.

To fix that failure without wasting cluster resources, this workflow separates the slow central-processor search from the fast graphics-processor folding calculation. First, Stage 3a runs the database search once for lone `CIDRalpha1.4` on standard processor nodes, saves the resulting alignment and templates into a reusable file, and tests on one graphics processor that the lone antigen folds to match the experimental crystal structure `8VDL`. Second, Stage 3b copies that saved alignment into all `38` complex input files while leaving the synthetic minibinder alignment-free, then folds all `38` complexes across `3` random seeds and `5` generated structures per seed (`15` predictions per complex) on graphics processors.

## Step 0: Understanding the Input Files and Residue Numbering

Every command in this guide starts from the `pfemp1/af3_callouts38_8vdl/` directory inside your repository checkout. Before running any prediction, it helps to see what each file format stores and how residue numbers map onto the experimental reference structure.

| File or extension | Format role | What is inside this project's file |
|---|---|---|
| `.fasta` (`inputs/target_cidra1_4.fasta`) | Plain-text amino acid sequence | A `>` title line followed by single-letter residue codes for the `252`-residue `CIDRalpha1.4` target. |
| `.csv` (`inputs/binders.csv`) | Comma-separated spreadsheet table | Names, PepSeq experimental selection groups, and `103`-residue sequences for the `38` minibinders. |
| `.pdb` (`../data/8VDL.pdb`) | Fixed-column experimental coordinates | Crystal structure of `HB3VAR03` `CIDRalpha1.4` bound to inhibitory antibody Fab C7. |
| `.json` (`05_af3/inputs/...`) | Structured key-value input file | Job names, random seeds, chain sequences, and cached alignments read by AlphaFold3. |
| `.cif` (`*_model.cif`) | Modern macromolecular coordinate file | Predicted atomic positions (`x, y, z` in Angstroms) and per-residue confidence scores (`pLDDT`). |

Inside crystal structure `8VDL.pdb`, two record sections describe Chain C (`CIDRalpha1.4`). Lines labeled `SEQRES` list the complete chemical sequence expressed for crystallography (`HB3VAR03` residues `567` to `719`, plus an `11`-residue C-terminal purification tag `RTGWSHPQFEK`). Lines labeled `ATOM` give measured three-dimensional `(x, y, z)` coordinates in Angstroms (`1 A = 0.1 nm`) only for atoms visible in the electron-density map, covering `76` residues across three flexible loop gaps while resolving all `31` residues of the `648-678` receptor-binding pocket.

Notice that the crystal structure uses full-length `HB3VAR03` numbering, where the three required binding hotspots sit at `F655`, `F656`, and `E666`. However, the `252`-residue construct assayed in PepSeq and folded here as Chain A begins earlier at residue `468` (`HB3VAR03 468-719`) and starts counting from `1`. Every residue number shifts by `-467` between the two numbering schemes (`AF3 Chain A = 8VDL Chain C - 467`), placing `F655`, `F656`, and `E666` at Chain A positions `188`, `189`, and `199`.

Inside that `252`-residue construct, Chain A positions `1` to `34` (`HB3VAR03 468-501`) come from an inter-domain segment upstream of the folded `CIDRalpha1.4` core (`502-719`). On the intact parasite protein, residue `468` connects covalently into the neighboring `DBLalpha` domain, whereas on the truncated PepSeq construct those `34` amino acids sit at a free N-terminus.

Run the local preparation and numbering checks to verify every sequence and generate `inputs/residue_map.json`:

```bash
python3 scripts/prepare_inputs.py
python3 scripts/verify_8vdl_mapping.py
```

Confirm that `verify_8vdl_mapping.py` reports `76/76` identical residues between the `ATOM` records in `8VDL.pdb` Chain C and `inputs/target_cidra1_4.fasta`.

## Step 1: Creating the Lone-Antigen Input File

AlphaFold3 reads JSON configuration files rather than raw `.fasta` text files. Run the following command to package the `252`-residue target sequence for Stage 3a:

```bash
python3 scripts/emit_stage3a_antigen.py --seeds 1 2 3
```

That writes `05_af3/inputs/antigen/cidra1-4-hb3var03-hb3__antigen.json` with this layout (shortened to show only the start of the sequence):

```json
{
  "name": "cidra1-4-hb3var03-hb3__antigen",
  "modelSeeds": [1, 2, 3],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "PDCGVECKNE..."
      }
    }
  ],
  "dialect": "alphafold3",
  "version": 1
}
```

Here `name` sets the output directory and file prefix, while `modelSeeds` supplies three integer starting seeds (`1`, `2`, and `3`). Each seed runs an independent fold pass and produces `5` candidate coordinates, yielding `15` total models so we can check reproducibility rather than judging from one lucky sample. Leaving out `unpairedMsa`, `pairedMsa`, and `templates` tells AlphaFold3 to search the sequence and structure databases automatically during Stage 3a, and `dialect` plus `version` satisfy AlphaFold3's required file header.

## Step 2: Searching Sequence Databases on Processor Nodes

Submit the Stage 3a database search on Gemini from inside `pfemp1/af3_callouts38_8vdl/`:

```bash
mkdir -p logs
sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)
```

Passing `$(pwd)` gives the batch script the exact directory path on shared storage so it finds your input JSON when SLURM dispatches the job to a compute node.

| Option or flag in `stage3a_antigen_msa.sbatch` | Where it applies | Purpose |
|---|---|---|
| `#SBATCH -p compute` | SLURM scheduler | Sends the database search to processor-only nodes so graphics cards stay free. |
| `#SBATCH --cpus-per-task=16 --mem=128G` | SLURM scheduler | Reserves `16` processor threads and `128` GB of memory to scan sequence databases. |
| `#SBATCH -t 6:00:00` | SLURM scheduler | Requests a `6`-hour time ceiling (`1` antigen usually finishes within an hour). |
| `#SBATCH --no-requeue` | SLURM scheduler | Prevents automatic job restarts on Gemini so queue-accounting counters stay clean. |
| `singularity exec -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp` | Software container | Launches AlphaFold3 inside its container while mounting cluster storage folders (`-B`). |
| `--input_dir` and `--output_dir` | AlphaFold3 | Reads `05_af3/inputs/antigen` and writes populated alignments to `05_af3/msa`. |
| `--model_dir` and `--db_dir` | AlphaFold3 | Points to pre-installed AlphaFold3 weights, sequence databases, and structure templates. |
| `--norun_inference` | AlphaFold3 | Stops immediately after building alignments and templates without folding on a GPU. |

Check your queue status with `squeue -u $USER`. Once the job finishes, read `logs/stage3a_msa_<jobid>.out` (where `<jobid>` is the numeric job number from `sbatch`). At the bottom of the script, `qc_stage3a_antigen.py` inspects the newly created `05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json` and verifies its depth.

On this `252`-residue target, the search collects `2,335` unpaired homologous sequences, `2,744` paired sequences, and `4` structural templates (`4V3D`, `4V3E`, `3C64`, and `5LGD`). Gemini's structure mirror includes entries released through September 28, 2022, whereas `8VDL` was released on October 9, 2024, so `8VDL` itself is never used as an input template and serves as a clean blind reference.

## Step 3: Folding the Lone Antigen on a Graphics Processor

Before folding `38` complexes, confirm that the cached alignment and templates reproduce the folded pocket of crystal `8VDL`. Submit the lone-antigen control job on one graphics processor:

```bash
sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)
```

Inside `hpc/stage3a_antigen_fold_qc.sbatch`, `#SBATCH -p gpu-a100 --gres=gpu:1` requests one NVIDIA A100 card, and `singularity exec --nv` exposes the node's graphics driver to the container. The script points `SINGULARITYENV_TMPDIR` and `SINGULARITYENV_XLA_CACHE_DIR` at node-local `/tmp` so temporary files and GPU compiler caches stay fast and isolated from other jobs. Passing `--json_path` points directly to the populated `*_data.json` file from Step 2, `--norun_data_pipeline` skips repeating the database search, and `--num_diffusion_samples 5` generates `5` candidate structures for each of the `3` random seeds (`15` predictions total).

AlphaFold3 writes the top-ranked coordinate file `*_model.cif`, all `15` individual draws under `seed-X_sample-Y/model.cif`, confidence summaries in `*_summary_confidences.json`, and a sorted table `ranking_scores.csv` under `05_af3/outputs/antigen_qc/cidra1-4-hb3var03-hb3__antigen/`. Wait for the job to leave `squeue`, then read `logs/stage3a_foldqc_<jobid>.out` where `qc_stage3a_antigen.py` checks two physical observables.

First, it reads per-residue confidence (`pLDDT`, scored from `0` to `100`), which AlphaFold3 writes into the B-factor column of each `.cif` file. Values above `70` indicate reliable local backbone geometry, and values above `90` indicate high confidence in side-chain packing. Second, it measures alpha-carbon root-mean-square deviation (`CA-RMSD`, in Angstroms) after aligning the predicted `CA` backbone onto crystal `8VDL` Chain C. Values below `2.0 A` show that the predicted fold agrees closely with the experimental crystal structure.

Look for `QC GATE: PASS` in the log file, corresponding to a median overall `pLDDT` of `93.5` (`96.6` across the `648-678` binding pocket), `1.41 A` `CA-RMSD` over all `76` resolved crystal residues, and `1.22 A` `CA-RMSD` across the `31`-residue binding pocket. Before starting all `38` complexes, it is good practice to open `*_model.cif` alongside `pfemp1/data/8VDL.pdb` in VMD or ChimeraX, align Chain A residues `181-211` onto crystal Chain C residues `648-678`, and check by eye that the binding helices match while the first `34` residues (`468-501`) extend loosely away from the folded domain.

## Step 4: Building and Checking the 38 Paired Complex Files

Once the standalone control passes QC, inject the cached Chain A alignment and template list into all `38` minibinder-antigen JSON inputs:

```bash
python3 scripts/build_stage3b_complex_jsons.py \
    --antigen_data_json 05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json \
    --seeds 1 2 3

python3 scripts/build_stage3b_complex_jsons.py --validate_only
```

This writes `38` files under `05_af3/inputs/complexes/` plus an index table at `05_af3/inputs_manifest.csv`. Inside every complex JSON, Chain A carries the exact evolutionary alignment and pre-cutoff templates gathered in Stage 3a, while Chain B sets empty strings for `unpairedMsa` and `pairedMsa` and an empty list `[]` for `templates`:

```json
"sequences": [
  {
    "protein": {
      "id": "A",
      "sequence": "PDCGVECKNE...",
      "unpairedMsa": "...2,335 sequences from Stage 3a...",
      "pairedMsa": "...2,744 sequences from Stage 3a...",
      "templates": [ "...4 PDB templates from Stage 3a..." ]
    }
  },
  {
    "protein": {
      "id": "B",
      "sequence": "...103-aa de novo minibinder...",
      "unpairedMsa": "",
      "pairedMsa": "",
      "templates": []
    }
  }
]
```

Running `--validate_only` verifies every generated file before submission to make sure Chain A contains at least two alignment sequences, Chain B has length `103` with empty alignment and template fields, and all `38` filenames match their internal `name` fields.

## Step 5: Folding All 38 Complexes Using a GPU Array Job

Submit the Stage 3b array job from `pfemp1/af3_callouts38_8vdl/`:

```bash
sbatch hpc/stage3b_complex_array.sbatch $(pwd)
```

Submitting `38` separate jobs would reload AlphaFold3's large model weights into GPU memory `38` separate times and flood the scheduler queue. Instead, `#SBATCH --array=1-4%4` submits `4` array tasks numbered `1` through `4` and allows all `4` (`%4`) to run concurrently on separate A100 GPUs. Each task reads a contiguous block of `10` complexes from `05_af3/inputs_manifest.csv` (tasks `1` to `3` fold `10` complexes each, and task `4` folds `8`), loads AlphaFold3's weights once, and folds its slice with `--norun_data_pipeline --num_diffusion_samples 5`.

The script is also safe to resubmit if a task is interrupted or hits its `4`-hour walltime. Before copying each JSON to `/tmp`, it checks whether `05_af3/outputs/complexes/<pred_id>/<pred_id>_model.cif` already exists and skips any complex that has already finished. Monitor the four tasks with `squeue -u $USER`, and once they exit, confirm that all `38` top models exist:

```bash
ls 05_af3/outputs/complexes/*/*_model.cif | wc -l
```

## Step 6: Scoring Confidence, Checking Convergence, and Inspecting Structures in VMD

Once all `38` output folders are present, summarize all `38 x 15 = 570` predicted models with:

```bash
python3 scripts/analyze_callouts38_complexes.py --af3_out_dir 05_af3/outputs/complexes --out_dir 06_metrics
python3 scripts/print_summary.py
```

These scripts write three summary files in `06_metrics/`: `callouts38_af3_summary.csv` (one summary row per minibinder), `callouts38_af3_all_samples.csv` (every individual draw across all `570` models), and `callouts38_af3_report.md`. Before interpreting those tables, keep clear what each confidence score measures and what it leaves unmeasured.

| Metric | What it measures physically | What it does not measure |
|---|---|---|
| `ipTM` (`0` to `1`) | Predicted accuracy of the relative orientation between Chain A and Chain B (`>= 0.75` suggests consistent docking). | It does not predict experimental binding free energy or dissociation constants (`Kd`). |
| `PAE` (in Angstroms) | Expected positional error on residue `j` when aligned onto residue `i` (`<= 2.5 A` to hotspots indicates tight geometric placement). | Low `PAE` verifies confident geometry inside the model rather than thermodynamic affinity. |
| 15-sample pose `CA-RMSD` | Backbone shift of Chain B across all `15` draws after aligning the `648-678` binding helices. | Small spread indicates model convergence across seeds, not conformational stability in water. |

To inspect the predicted complexes visually on your local machine after copying the `38` top `*_model.cif` files into `../../_inbox/callouts38_8vdl_top_cifs/` (and all `570` sample files if re-running `cluster_binding_modes.py`), run:

```bash
python3 scripts/prep_vmd_complex.py --all \
    --cif_dir ../../_inbox/callouts38_8vdl_top_cifs \
    --out_dir ../../_inbox/callouts38_8vdl_vmd/aligned_pdbs

python3 scripts/cluster_binding_modes.py
```

`prep_vmd_complex.py` converts each `.cif` file to `.pdb` format and aligns every structure onto crystal `8VDL` Chain C so all `38` complexes share one coordinate frame when loaded together in VMD. When inspecting any complex in VMD, separate two distinct regions along Chain A:

The folded `CIDRalpha1.4` core spans Chain A residues `35` to `252` (`HB3VAR03 502-719`), with the three required hotspots `F655`, `F656`, and `E666` at Chain A residues `188`, `189`, and `199`. Displaying `chain A and resid 188 189 199` in Licorice representation alongside `chain B` residues within `4.5 A` shows directly whether the minibinder packs against the binding pocket in the same site as inhibitory antibody Fab C7.

Meanwhile, Chain A residues `1` to `34` (`HB3VAR03 468-501`) form the loose upstream construct segment that connects to `DBLalpha` on intact PfEMP1 rather than hanging free. Uncontacted models leave those `34` residues at low confidence (`pLDDT` `40` to `45`), whereas AlphaFold3 sometimes packs that free segment along the side of a minibinder (`r = +0.85` between tail contact count and tail `pLDDT`). Separating `502-719` folded-core contacts from `468-501` tail contacts in `06_metrics/callouts38_binding_modes.csv` makes clear which candidates lock strictly into the receptor-binding cleft versus those that rely on the cut construct terminus.

## Common Mistakes to Watch For

| Common mistake | How to avoid it |
|---|---|
| Running Python prep or folding scripts on a cluster login node | Run local preparation on your workstation (or inside an interactive `compute` shell on Gemini) and reserve login nodes for `git` and `sbatch`. |
| Launching Stage 3b before inspecting Stage 3a | Always verify `QC GATE: PASS` in `logs/stage3a_foldqc_*.out` (`CA-RMSD < 2.0 A` on `648-678`) before folding all `38` complexes. |
| Mixing up crystal and AF3 residue numbers in VMD | Remember the `-467` offset: hotspots `655, 656, 666` in `8VDL` Chain C are `188, 189, 199` in AF3 Chain A. |
| Checking only the rank-0 top model | Inspect worst-case `ipTM` and maximum 15-sample pose `CA-RMSD` in `callouts38_binding_modes.csv`; several designs score high on one seed while rotating away on others. |
