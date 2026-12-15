# AlphaFold3 Complex Prediction and Hotspot Analysis for the 38 Callout Minibinders

In the prior October 8 run (`pfemp1/af3_callouts38/`), AlphaFold3 (AF3) predicted all 38 callout minibinders in complex with CIDRalpha1.4 using `--norun_data_pipeline` and a single-sequence alignment on both chains. Because the 252-residue CIDRalpha1.4 domain received no evolutionary signal and no structural templates, Chain A collapsed to a median pLDDT between 36 and 40 across all complexes, rendering the resulting interface metrics uninterpretable. This directory stages a two-stage pipeline targeting HB3VAR03 CIDRalpha1.4 (`cidra1-4-hb3var03-hb3`) that builds and caches the antigen alignment and templates once on CPU, verifies antigen folding against crystal `8VDL` Chain C before launching complexes, and then folds all 38 binder-antigen complexes across 3 model seeds and 5 diffusion samples per seed while keeping the de novo binder MSA-free.

## Target Construct and Residue Mapping

We use the 252-residue `cidra1-4-hb3var03-hb3` sequence from `pfemp1/data/variants/panel6.fasta` as Chain A (`inputs/target_cidra1_4.fasta`). This construct spans HB3VAR03 residues 468 to 719, matching the antigen assayed in PepSeq and matching the Latent-X design numbering (`lx_hotspots = {"A": ["188", "189", "199"]}`). By contrast, `SEQRES` Chain C in `pfemp1/data/8VDL.pdb` covers HB3VAR03 residues 567 to 719 followed by an 11-residue C-terminal Strep-tag (`RTGWSHPQFEK`), and the crystal coordinates resolve 76 of those residues across three internal gaps (591 to 613, 628 to 647, and 681 to 696). All 76 resolved `8VDL` Chain C residues align without mismatches to the 252-residue target at a constant offset of `-467` (`AF3 Chain A = 8VDL Chain C - 467`), and all 31 residues of the EB/EBS helix-kinked-helix motif (648 to 678) are resolved in `8VDL`.

| Structural feature | 8VDL Chain C numbering | AF3 Chain A numbering | Sequence / residues verified |
|---|---|---|---|
| Native overlap with 8VDL SEQRES | 567 to 719 | 100 to 252 | 153/153 residues identical |
| Resolved crystal CA atoms | 575 to 709 (with 3 gaps) | 108 to 242 | 76/76 residues identical |
| EB/EBS motif | 648 to 678 | 181 to 211 | `NDLFDSFFFQVIYKFNEGEAKWNELKENLKK` (31/31 resolved) |
| Design epitope window | 651 to 670 | 184 to 203 | `FDSFFFQVIYKFNEGEAKWN` |
| Core conserved triad | 655, 656, 666 | 188, 189, 199 | `F`, `F`, `E` |
| Fab C7 epitope (<= 4.5 A in 8VDL) | 652, 653, 655, 656, 657, 659, 660, 661, 666, 667, 669, 670, 673 | 185, 186, 188, 189, 190, 192, 193, 194, 199, 200, 202, 203, 206 | 13/13 residues verified directly against Chains H and L |

## Template Strategy

Crystal structure `8VDL` was released on October 9, 2024 (`REVDAT 1` in `pfemp1/data/8VDL.pdb`), which falls after AF3's standard template cutoff date of September 30, 2021. As a result, AF3's default `--norun_inference` data pipeline will not match `8VDL` itself unless the local Gemini database carries a post-2024 mirror and cutoff override, though pre-cutoff CIDRalpha1 structures such as `4V3D` remain available. We run Stage 3a with AF3's standard MSA search and default pre-cutoff template selection first rather than forcing a custom template, because `8VDL` Chain C is Fab-bound and missing 176 of 252 domain residues. Before submitting Stage 3b, Stage 3a folds the lone antigen and evaluates the EB/EBS motif against `8VDL` (`median pLDDT >= 75` and `CA-RMSD <= 2.0 A`). If Stage 3a fails that gate, we will inject a cleaned `8VDL` Chain C mmCIF template (with Fab chains H/L, Zn ions, waters, and the Strep-tag removed) before folding the complexes.

## Directory Layout and Cluster Conventions

All scripts use only the Python 3 standard library so they run identically on macOS and on Gemini without a separate conda environment. All SLURM jobs include `#SBATCH --no-requeue`, stage temporary inputs and compilation caches on node-local `/tmp`, and match Gemini's verified AF3 3.0.1 paths: container `/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif`, weights `/ref_genomes/alphafold/alphafold3/models`, databases `/ref_genomes/alphafold/alphafold3/`, and bind mounts `-B /home,/scratch,/tgen_labs,/ref_genomes,/tmp`. GPU jobs default to `gpu-a100` (and automatically apply V100 XLA flags if submitted with `-p gpu-v100`).

| Stage | Script or sbatch | Partition / resources | Purpose |
|---|---|---|---|
| Input prep (local) | `scripts/prepare_inputs.py` | local CPU | Builds `target_cidra1_4.fasta`, `binders.csv`, and `manifest.csv` |
| Residue mapping (local) | `scripts/verify_8vdl_mapping.py` | local CPU | Asserts `8VDL` Chain C mapping and writes `inputs/residue_map.json` |
| Stage 3a MSA | `hpc/stage3a_antigen_msa.sbatch` | `compute`, 16 CPUs, 128 GB, 6 h (`cshort`) | Runs `--norun_inference` once for Chain A and checks MSA depth |
| Stage 3a QC fold | `hpc/stage3a_antigen_fold_qc.sbatch` | `gpu-a100`, 1 GPU, 8 CPUs, 64 GB, 2 h (`axshort`) | Folds Chain A alone (3 seeds x 5 samples) and checks pLDDT and RMSD to `8VDL` |
| Stage 3b JSON build | `scripts/build_stage3b_complex_jsons.py` | compute shell or local | Injects cached Chain A MSA/templates and sets Chain B MSA-free |
| Stage 3b complexes | `hpc/stage3b_complex_array.sbatch` | `gpu-a100`, `--array=1-4%4`, 8 CPUs, 64 GB, 4 h (`ashort`) | Folds all 38 complexes (3 seeds x 5 samples, 10 complexes per task) |
| Post-run analysis | `scripts/analyze_callouts38_complexes.py` | compute shell or local | Computes QC, interface PAE, hotspot contacts, Fab C7 clashes, and group tables |

## Running on Gemini

Sync the repository on Gemini, submit Stage 3a, wait for the antigen QC gate to pass, and then build and submit Stage 3b:

```bash
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/af3_callouts38_8vdl
mkdir -p logs

# Stage 3a (CPU): build and cache Chain A MSA + default PDB templates once
sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)

# After Stage 3a MSA finishes, run the single-antigen GPU fold QC check
sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)
```

To inspect live GPU utilization on a running job, run `srun --jobid=<id> --overlap --cpu-bind=none --ntasks=1 nvidia-smi`. Verify in `logs/stage3a_foldqc_*.out` that `QC GATE: PASS` is printed before proceeding to Stage 3b:

```bash
# Stage 3b: build the 38 paired complex JSONs (Chain A cached, Chain B MSA-free) and validate
python3 scripts/build_stage3b_complex_jsons.py \
    --antigen_data_json 05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json \
    --seeds 1 2 3

python3 scripts/build_stage3b_complex_jsons.py --validate_only

# Submit the 4-task GPU array (38 complexes, 10 per task, 3 seeds x 5 diffusion samples)
sbatch hpc/stage3b_complex_array.sbatch $(pwd)
```

Once Stage 3b finishes, run the post-run analysis (either on Gemini or locally after syncing `05_af3/outputs/complexes` back):

```bash
python3 scripts/analyze_callouts38_complexes.py \
    --af3_out_dir 05_af3/outputs/complexes \
    --out_dir 06_metrics
```

This writes `06_metrics/callouts38_af3_summary.csv`, `06_metrics/callouts38_af3_all_samples.csv`, and `06_metrics/callouts38_af3_report.md`.
