# AlphaFold3 Walkthrough: 38 Callout Minibinders on HB3VAR03 CIDRalpha1.4

## Background

This directory folds the `38` PepSeq synthesis callout minibinders in [inputs/binders.csv](inputs/binders.csv) (`18` cross-variant breadth hits, `10` top fold-change `CIDRalpha1.4` hits, and `10` top fold-change `CIDRalpha1.1` hits, grouped in [inputs/manifest.csv](inputs/manifest.csv)) bound to the `252`-residue `HB3VAR03 CIDRalpha1.4` target in [inputs/target_cidra1_4.fasta](inputs/target_cidra1_4.fasta). To apply the same workflow to a different antigen or minibinder set, replace the target FASTA sequence in Stage 3a to cache that antigen's `*_data.json` and supply your desired binder CSV in Stage 3b.

AlphaFold3 predicts protein structures by combining amino acid sequences with multiple sequence alignments (MSAs) of related natural proteins and known experimental templates from the Protein Data Bank. When two positions mutate together across thousands of related natural sequences, those positions usually sit near each other in the folded protein, giving the model strong geometric distance constraints.

Our two chains differ in how much evolutionary data they have. `CIDRalpha1.4` is a natural parasite domain with thousands of sequenced relatives, whereas our `103`-residue minibinders were designed from scratch and fold from sequence alone without natural alignments. In our October 8 run (`pfemp1/af3_callouts38`), `--norun_data_pipeline` skipped the database search before any alignment was gathered for `CIDRalpha1.4`, so the minibinders folded while the antigen lost its binding pocket.

To prevent that failure without repeating the slow database search `38` times, Stage 3a runs the search once on standard processor nodes, verifies that lone `CIDRalpha1.4` folds to match crystal structure `8VDL`, and saves the alignment in a reusable JSON file. Stage 3b then copies that alignment into all `38` complex inputs while keeping the synthetic minibinders alignment-free on graphics processors.

## Input Files and Residue Numbering

All commands below start inside `pfemp1/af3_callouts38_8vdl/`. Each file extension in the workflow serves one specific role.

| File | Format | Contents |
|---|---|---|
| [inputs/target_cidra1_4.fasta](inputs/target_cidra1_4.fasta) | FASTA | A `>` header line followed by single-letter codes for the `252`-residue `CIDRalpha1.4` target. |
| [inputs/binders.csv](inputs/binders.csv) and [inputs/manifest.csv](inputs/manifest.csv) | CSV | Names, `103`-residue sequences, and PepSeq selection groups for the `38` minibinders. |
| [../data/8VDL.pdb](../data/8VDL.pdb) | PDB | Crystal coordinates of `HB3VAR03` `CIDRalpha1.4` (Chain C) bound to antibody Fab C7. |
| `05_af3/inputs/.../*.json` | JSON | Job name, random seeds, sequences, and cached alignments read by AlphaFold3. |
| `*_model.cif` | mmCIF | Predicted `(x, y, z)` atomic coordinates in Angstroms and per-residue `pLDDT` confidence scores. |

Inside `8VDL.pdb`, `SEQRES` lines list the full crystallized sequence (`HB3VAR03` residues `567` to `719` plus an `11`-residue tag `RTGWSHPQFEK`), whereas `ATOM` lines hold measured coordinates for the `76` residues resolved in electron density, including all `31` residues of the `648-678` binding pocket. Because the `252`-residue PepSeq construct (`HB3VAR03 468-719`) starts at residue `468` and numbers Chain A from `1`, every residue index shifts by `-467` (`AF3 Chain A = 8VDL Chain C - 467`), placing hotspots `F655`, `F656`, and `E666` at Chain A positions `188`, `189`, and `199`. Residues `1` to `34` (`468-501`) form an upstream linker cut away from `DBLalpha`, while residues `35` to `252` (`502-719`) form the folded core.

Run the local preparation scripts to verify all sequences and build `inputs/residue_map.json`, confirming `76/76` identical residues against `8VDL` Chain C:

```bash
python3 scripts/prepare_inputs.py
python3 scripts/verify_8vdl_mapping.py
```

## Python Helper Scripts

None of these Python scripts run AlphaFold3 itself; they automate building the `.json` inputs and measuring the `.cif` and `.json` outputs so you do not have to prepare `38` inputs or score `570` models by hand.

| Script | Reads | What it does and writes |
|---|---|---|
| [scripts/prepare_inputs.py](scripts/prepare_inputs.py) | `panel6.fasta`, PepSeq callout CSVs, callout zip | Extracts and cross-checks sequences into [inputs/target_cidra1_4.fasta](inputs/target_cidra1_4.fasta), [inputs/binders.csv](inputs/binders.csv), and [inputs/manifest.csv](inputs/manifest.csv). |
| [scripts/verify_8vdl_mapping.py](scripts/verify_8vdl_mapping.py) | [../data/8VDL.pdb](../data/8VDL.pdb), [inputs/target_cidra1_4.fasta](inputs/target_cidra1_4.fasta) | Checks the `-467` residue shift and Fab C7 contacts (`< 4.5 A`), writing [inputs/residue_map.json](inputs/residue_map.json). |
| [scripts/emit_stage3a_antigen.py](scripts/emit_stage3a_antigen.py) | [inputs/target_cidra1_4.fasta](inputs/target_cidra1_4.fasta) | Packages the single Chain A sequence and random seeds into the Stage 3a input JSON. |
| [scripts/qc_stage3a_antigen.py](scripts/qc_stage3a_antigen.py) | Stage 3a `*_data.json`, fold CIFs, [../data/8VDL.pdb](../data/8VDL.pdb) | Prints MSA sequence depth, templates, `pLDDT`, `8VDL` `CA-RMSD`, and `QC GATE: PASS`. |
| [scripts/build_stage3b_complex_jsons.py](scripts/build_stage3b_complex_jsons.py) | Stage 3a `*_data.json`, [inputs/binders.csv](inputs/binders.csv) | Writes and validates the `38` paired JSONs with cached Chain A alignments and empty Chain B alignments. |
| [scripts/analyze_callouts38_complexes.py](scripts/analyze_callouts38_complexes.py) | All `570` complex CIFs and confidence JSONs | Computes `ipTM`, `PAE`, hotspot distances, and Fab clashes into `06_metrics/` CSVs and MD report. |
| [scripts/print_summary.py](scripts/print_summary.py) | [06_metrics/callouts38_af3_summary.csv](06_metrics/callouts38_af3_summary.csv) | Formats and prints a compact terminal table ranking all `38` complexes. |
| [scripts/prep_vmd_complex.py](scripts/prep_vmd_complex.py) | Top-ranked `*_model.cif`, [../data/8VDL.pdb](../data/8VDL.pdb) | Aligns predicted complexes onto `8VDL` Chain C and exports `.pdb` files for VMD inspection. |
| [scripts/cluster_binding_modes.py](scripts/cluster_binding_modes.py) | All `570` sample CIFs, [inputs/manifest.csv](inputs/manifest.csv) | Computes 15-sample pose `CA-RMSD`, per-residue `pLDDT`, and `502-719` core vs. `468-501` tail contacts into `callouts38_binding_modes.csv`. |

## Stage 3a: Antigen Alignment and Standalone Control

First package the `252`-residue target sequence into an input JSON file (`05_af3/inputs/antigen/cidra1-4-hb3var03-hb3__antigen.json`) using three random seeds (`1`, `2`, `3`), each of which will produce five structures (`15` total models):

```bash
python3 scripts/emit_stage3a_antigen.py --seeds 1 2 3
```

That writes the starting AlphaFold3 input JSON (`cidra1-4-hb3var03-hb3__antigen.json`):

```json
{
  "name": "cidra1-4-hb3var03-hb3__antigen",
  "modelSeeds": [1, 2, 3],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "PDCGVECKNETCTPKTVIYPDCGKNEKYEPPGD..."
      }
    }
  ],
  "dialect": "alphafold3",
  "version": 1
}
```

Leaving out `unpairedMsa`, `pairedMsa`, and `templates` in that initial JSON tells AlphaFold3 to run its sequence and template search automatically. Submit the processor-only search on Gemini:

```bash
mkdir -p logs
sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)
```

Inside [hpc/stage3a_antigen_msa.sbatch](hpc/stage3a_antigen_msa.sbatch), `#SBATCH` headers ask the SLURM scheduler for CPU resources, and `singularity exec` launches Google DeepMind's official AlphaFold3 program (`/app/alphafold/run_alphafold.py`, pre-installed inside the `alphafold_3.0.1.sif` container rather than a script we wrote). Every command-line flag passed to `run_alphafold.py` is a built-in AlphaFold3 option:

```bash
#!/usr/bin/env bash
#SBATCH -J af3_c38_msa
#SBATCH -p compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH -t 6:00:00
#SBATCH --no-requeue
#SBATCH -o logs/stage3a_msa_%j.out
#SBATCH -e logs/stage3a_msa_%j.err

module load singularity
SIF="${SIF:-/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif}"
MODEL_DIR="${MODEL_DIR:-/ref_genomes/alphafold/alphafold3/models}"
DB_DIR="${DB_DIR:-/ref_genomes/alphafold/alphafold3/}"

singularity exec \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --input_dir    "${IN_DIR}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_inference
```

A Singularity `.sif` file packages AlphaFold3, Python, and all of its software libraries into one self-contained image so cluster system updates cannot break it. Because a container starts isolated from the cluster's filesystem, `-B /home,/scratch,/tgen_labs,/ref_genomes,/tmp` bind-mounts those host directories directly into the same paths inside the container without copying any data, letting AlphaFold3 read your inputs on `/tgen_labs`, scan databases on `/ref_genomes`, store temporary files in fast local `/tmp`, and write results straight back to `/tgen_labs`.

| Flag or line in `stage3a_antigen_msa.sbatch` | Purpose |
|---|---|
| `#SBATCH -p compute --cpus-per-task=16 --mem=128G` | Runs database search on CPU nodes (`16` threads, `128` GB RAM) without holding a GPU idle. |
| `#SBATCH -o logs/stage3a_msa_%j.out` and `-e ..._%j.err` | Captures terminal output and errors per job (`%j` expands to the job ID; `mkdir -p logs` ensures `logs/` exists first). |
| `#SBATCH --no-requeue` | Prevents automatic job restarts on Gemini so scheduler job limits remain accurate. |
| `module load singularity` | Makes the `singularity` container command available inside the batch shell. |
| `singularity exec -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp "${SIF}"` | Runs a command inside the AlphaFold3 `.sif` container with those host directories bind-mounted at identical paths. |
| `python /app/alphafold/run_alphafold.py` | Google DeepMind's built-in AlphaFold3 entrypoint inside the container (not a repository script). |
| `--input_dir` and `--output_dir` | Built-in AlphaFold3 flags telling `run_alphafold.py` to process every `.json` in `05_af3/inputs/antigen` and write outputs to `05_af3/msa`. |
| `--model_dir` and `--db_dir` | Built-in AlphaFold3 flags pointing to DeepMind's trained model weights and Gemini's shared sequence and PDB databases. |
| `--norun_inference` | Stops after writing alignments and templates into `*_data.json` without running GPU folding. |

Monitor the queue with `squeue -u $USER`, then inspect `logs/stage3a_msa_<jobid>.out` where `qc_stage3a_antigen.py` checks `05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json`. It should report `2,335` unpaired sequences, `2,744` paired sequences, and `4` templates (`4V3D`, `4V3E`, `3C64`, `5LGD`); `8VDL` is absent because Gemini's PDB mirror cutoff is September 28, 2022 (`8VDL` was released October 9, 2024).

Next run the standalone antigen fold on one graphics processor to verify that those alignments reproduce `8VDL` before launching `38` complexes:

```bash
sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)
```

Here [hpc/stage3a_antigen_fold_qc.sbatch](hpc/stage3a_antigen_fold_qc.sbatch) switches to a GPU node (`-p gpu-a100 --gres=gpu:1`) and skips the search step:

```bash
#SBATCH -J af3_c38_agqc
#SBATCH -p gpu-a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH -t 2:00:00
#SBATCH --no-requeue

singularity exec --nv \
    -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp \
    "${SIF}" \
    python /app/alphafold/run_alphafold.py \
        --json_path    "${MSA_JSON}" \
        --model_dir    "${MODEL_DIR}" \
        --db_dir       "${DB_DIR}" \
        --output_dir   "${OUT_DIR}" \
        --norun_data_pipeline \
        --num_diffusion_samples 5
```

| Flag in `stage3a_antigen_fold_qc.sbatch` | Purpose |
|---|---|
| `singularity exec --nv` | Exposes the host node's NVIDIA A100 GPU driver inside the container (omitted on CPU-only `compute` jobs). |
| `--json_path "${MSA_JSON}"` | Points `run_alphafold.py` at one specific `.json` file (instead of looping over a folder via `--input_dir`). |
| `--norun_data_pipeline` | Tells `run_alphafold.py` to skip sequence and template searching and fold from the alignments already stored in `*_data.json`. |
| `--num_diffusion_samples 5` | Generates `5` separate coordinate predictions for each seed in `modelSeeds` (`3` seeds x `5` samples = `15` models). |

The GPU batch script also sets `SINGULARITYENV_TMPDIR` and `SINGULARITYENV_XLA_CACHE_DIR` before calling `singularity exec`, forwarding node-local `/tmp` scratch and GPU compiler cache paths into the isolated container so concurrent jobs never collide on shared network storage.

When the job finishes, check `logs/stage3a_foldqc_<jobid>.out` for `QC GATE: PASS`. That checks `pLDDT` (per-residue local confidence from `0` to `100` in the `.cif` B-factor column; median `93.5` overall and `96.6` in `648-678`) and `CA-RMSD` (average alpha-carbon distance in Angstroms after aligning onto `8VDL` Chain C; `1.41 A` over all `76` crystal residues and `1.22 A` on `648-678`). Before moving to Stage 3b, open `05_af3/outputs/antigen_qc/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_model.cif` alongside `pfemp1/data/8VDL.pdb` in VMD or ChimeraX and verify that `181-211` aligns onto `648-678`.

## Stage 3b: Paired Complex Predictions

Once Stage 3a passes, copy the cached Chain A alignment and templates into all `38` binder-antigen JSONs and validate every file:

```bash
python3 scripts/build_stage3b_complex_jsons.py \
    --antigen_data_json 05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json \
    --seeds 1 2 3

python3 scripts/build_stage3b_complex_jsons.py --validate_only
```

Each resulting complex JSON (`05_af3/inputs/complexes/dp4-15715__cidra1-4-hb3var03-hb3.json`) pairs the alignment-backed antigen (Chain A) with an alignment-free synthetic minibinder (Chain B):

```json
{
  "name": "dp4-15715__cidra1-4-hb3var03-hb3",
  "modelSeeds": [1, 2, 3],
  "sequences": [
    {
      "protein": {
        "id": "A",
        "sequence": "PDCGVECKNETCTPKTVIYPDCGKNEKYEPPGD...",
        "unpairedMsa": ">query\nPDCGVECKNE...\n...2,335 sequences...",
        "pairedMsa": ">query\nPDCGVECKNE...\n...2,744 sequences...",
        "templates": [ "...4 PDB templates (4V3D, 4V3E, 3C64, 5LGD)..." ]
      }
    },
    {
      "protein": {
        "id": "B",
        "sequence": "GAKAKITDKKVGNETTDLTVDCTLPNSITTEDQ...",
        "unpairedMsa": "",
        "pairedMsa": "",
        "templates": []
      }
    }
  ],
  "dialect": "alphafold3",
  "version": 2
}
```

Submit the GPU array job ([hpc/stage3b_complex_array.sbatch](hpc/stage3b_complex_array.sbatch)) and wait for all `38` top models:

```bash
sbatch hpc/stage3b_complex_array.sbatch $(pwd)
ls 05_af3/outputs/complexes/*/*_model.cif | wc -l
```

Here `--array=1-4%4` splits the `38` complexes across `4` concurrent GPU tasks of up to `10` complexes each so AlphaFold3 loads its weights into GPU memory `4` times instead of `38`. Each task copies unfinished inputs to node-local `/tmp` and skips any complex whose `*_model.cif` already exists, making the job safe to resubmit if interrupted.

## Analysis and Structure Inspection

Run the scoring scripts to compile all `38 x 15 = 570` predictions into summary CSVs under `06_metrics/`:

```bash
python3 scripts/analyze_callouts38_complexes.py --af3_out_dir 05_af3/outputs/complexes --out_dir 06_metrics
python3 scripts/print_summary.py
```

| Metric | What it measures | What it does not measure |
|---|---|---|
| `ipTM` (`0` to `1`) | Predicted accuracy of the relative Chain A to Chain B orientation (`>= 0.75` across all `15` models indicates consistent placement). | Experimental binding free energy or dissociation constant (`Kd`). |
| `PAE` (Angstroms) | Expected positional uncertainty between residue pairs (`<= 2.5 A` to hotspots indicates tight geometric placement). | Thermodynamic stability in water or experimental affinity. |
| 15-sample pose `CA-RMSD` | Backbone shift of Chain B across all `15` models after aligning the `648-678` binding helices. | Only checks seed-to-seed model convergence; check worst-case values in `callouts38_binding_modes.csv`, not just rank 0. |

After copying the `38` `*_model.cif` files into `../../_inbox/callouts38_8vdl_top_cifs/`, align all complexes onto `8VDL` Chain C for VMD inspection and separate core contacts from upstream tail contacts:

```bash
python3 scripts/prep_vmd_complex.py --all \
    --cif_dir ../../_inbox/callouts38_8vdl_top_cifs \
    --out_dir ../../_inbox/callouts38_8vdl_vmd/aligned_pdbs

python3 scripts/cluster_binding_modes.py
```

When opening the aligned `.pdb` files in VMD, highlight `chain A and resid 188 189 199` (`F655`, `F656`, `E666`) alongside `chain B` residues within `4.5 A`. Inspect contacts to the folded core (`chain A and resid 35 to 252`, `502-719`) separately from contacts to the loose upstream segment (`chain A and resid 1 to 34`, `468-501`), which connects directly to `DBLalpha` on intact PfEMP1 rather than remaining free.
