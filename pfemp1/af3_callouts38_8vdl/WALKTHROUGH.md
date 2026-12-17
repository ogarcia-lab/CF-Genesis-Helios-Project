# AlphaFold3 Walkthrough: 38 Callout Minibinders on HB3VAR03 CIDRalpha1.4

## Background

AlphaFold3 predicts protein structures by combining amino acid sequences with multiple sequence alignments (MSAs) of related natural proteins and known experimental templates from the Protein Data Bank. When two positions mutate together across thousands of related natural sequences, those positions usually sit near each other in the folded protein, giving the model strong geometric distance constraints.

Our two chains differ in how much evolutionary data they have. `CIDRalpha1.4` is a natural parasite domain with thousands of sequenced relatives, whereas our `103`-residue minibinders were designed from scratch and fold from sequence alone without natural alignments. In our October 8 run (`pfemp1/af3_callouts38`), `--norun_data_pipeline` skipped the database search before any alignment was gathered for `CIDRalpha1.4`, so the minibinders folded while the antigen lost its binding pocket.

To prevent that failure without repeating the slow database search `38` times, Stage 3a runs the search once on standard processor nodes, verifies that lone `CIDRalpha1.4` folds to match crystal structure `8VDL`, and saves the alignment in a reusable JSON file. Stage 3b then copies that alignment into all `38` complex inputs while keeping the synthetic minibinders alignment-free on graphics processors.

## Input Files and Residue Numbering

All commands below start inside `pfemp1/af3_callouts38_8vdl/`. Each file extension in the workflow serves one specific role.

| File | Format | Contents |
|---|---|---|
| `inputs/target_cidra1_4.fasta` | FASTA | A `>` header line followed by single-letter codes for the `252`-residue `CIDRalpha1.4` target. |
| `inputs/binders.csv` | CSV | Names, PepSeq selection groups, and `103`-residue sequences for the `38` minibinders. |
| `../data/8VDL.pdb` | PDB | Crystal coordinates of `HB3VAR03` `CIDRalpha1.4` (Chain C) bound to antibody Fab C7. |
| `05_af3/inputs/.../*.json` | JSON | Job name, random seeds, sequences, and cached alignments read by AlphaFold3. |
| `*_model.cif` | mmCIF | Predicted `(x, y, z)` atomic coordinates in Angstroms and per-residue `pLDDT` confidence scores. |

Inside `8VDL.pdb`, `SEQRES` lines list the full crystallized sequence (`HB3VAR03` residues `567` to `719` plus an `11`-residue tag `RTGWSHPQFEK`), whereas `ATOM` lines hold measured coordinates for the `76` residues resolved in electron density, including all `31` residues of the `648-678` binding pocket. Because the `252`-residue PepSeq construct (`HB3VAR03 468-719`) starts at residue `468` and numbers Chain A from `1`, every residue index shifts by `-467` (`AF3 Chain A = 8VDL Chain C - 467`), placing hotspots `F655`, `F656`, and `E666` at Chain A positions `188`, `189`, and `199`. Residues `1` to `34` (`468-501`) form an upstream linker cut away from `DBLalpha`, while residues `35` to `252` (`502-719`) form the folded core.

Run the local preparation scripts to verify all sequences and build `inputs/residue_map.json`, confirming `76/76` identical residues against `8VDL` Chain C:

```bash
python3 scripts/prepare_inputs.py
python3 scripts/verify_8vdl_mapping.py
```

## Stage 3a: Antigen Alignment and Standalone Control

First package the `252`-residue target sequence into an input JSON file (`05_af3/inputs/antigen/cidra1-4-hb3var03-hb3__antigen.json`) using three random seeds (`1`, `2`, `3`), each of which will produce five structures (`15` total models):

```bash
python3 scripts/emit_stage3a_antigen.py --seeds 1 2 3
```

Leaving out `unpairedMsa`, `pairedMsa`, and `templates` in that initial JSON tells AlphaFold3 to run its sequence and template search automatically. Submit the processor-only search on Gemini:

```bash
mkdir -p logs
sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)
```

| Flag in `stage3a_antigen_msa.sbatch` | Purpose |
|---|---|
| `#SBATCH -p compute --cpus-per-task=16 --mem=128G` | Runs database search on CPU nodes (`16` threads, `128` GB RAM) without holding a GPU idle. |
| `#SBATCH --no-requeue` | Prevents automatic job restarts on Gemini so scheduler job limits remain accurate. |
| `singularity exec -B /home,/scratch,/tgen_labs,/ref_genomes,/tmp` | Runs the AlphaFold3 container while making shared cluster storage visible inside it (`-B`). |
| `--norun_inference` | Stops after writing alignments and templates into `*_data.json` without running GPU folding. |

Monitor the queue with `squeue -u $USER`, then inspect `logs/stage3a_msa_<jobid>.out` where `qc_stage3a_antigen.py` checks `05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json`. It should report `2,335` unpaired sequences, `2,744` paired sequences, and `4` templates (`4V3D`, `4V3E`, `3C64`, `5LGD`); `8VDL` is absent because Gemini's PDB mirror cutoff is September 28, 2022 (`8VDL` was released October 9, 2024).

Next run the standalone antigen fold on one graphics processor to verify that those alignments reproduce `8VDL` before launching `38` complexes:

```bash
sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)
```

| Flag in `stage3a_antigen_fold_qc.sbatch` | Purpose |
|---|---|
| `singularity exec --nv` | Gives the AlphaFold3 container access to the node's NVIDIA A100 GPU. |
| `--json_path ... --norun_data_pipeline` | Reads the cached `*_data.json` directly and skips repeating the CPU database search. |
| `--num_diffusion_samples 5` | Generates `5` candidate coordinate sets for each of the `3` random seeds (`15` structures). |

When the job finishes, check `logs/stage3a_foldqc_<jobid>.out` for `QC GATE: PASS`. That checks `pLDDT` (per-residue local confidence from `0` to `100` in the `.cif` B-factor column; median `93.5` overall and `96.6` in `648-678`) and `CA-RMSD` (average alpha-carbon distance in Angstroms after aligning onto `8VDL` Chain C; `1.41 A` over all `76` crystal residues and `1.22 A` on `648-678`). Before moving to Stage 3b, open `05_af3/outputs/antigen_qc/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_model.cif` alongside `pfemp1/data/8VDL.pdb` in VMD or ChimeraX and verify that `181-211` aligns onto `648-678`.

## Stage 3b: Paired Complex Predictions

Once Stage 3a passes, copy the cached Chain A alignment and templates into all `38` binder-antigen JSONs and validate every file:

```bash
python3 scripts/build_stage3b_complex_jsons.py \
    --antigen_data_json 05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json \
    --seeds 1 2 3

python3 scripts/build_stage3b_complex_jsons.py --validate_only
```

Chain A receives the cached `unpairedMsa`, `pairedMsa`, and `templates` from Stage 3a, whereas Chain B keeps empty alignment strings (`""`) and an empty template list (`[]`) because the synthetic minibinders have no natural homologs. Submit the GPU array job and wait for all `38` top models:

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
