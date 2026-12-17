# AlphaFold3 Complex Prediction and Hotspot Analysis for the 38 Callout Minibinders

For a beginner-friendly, step-by-step guide explaining every file format (FASTA, PDB, JSON, mmCIF), SLURM flag, AlphaFold3 parameter, confidence metric, and VMD verification check in this pipeline, see [WALKTHROUGH.md](WALKTHROUGH.md).

In our initial October 8 run (`pfemp1/af3_callouts38/`), AlphaFold3 predicted the 38 PepSeq callout minibinders in complex with CIDRalpha1.4 using `--norun_data_pipeline` and a single-sequence alignment on both chains. Omitting a multiple sequence alignment (MSA) left the 103-residue de novo minibinders well folded (median pLDDT 84), while leaving the natural 252-residue CIDRalpha1.4 antigen without evolutionary covariation so that Chain A collapsed to a median pLDDT of 36 to 40 and lost its binding pocket.

This directory implements a two-stage AlphaFold3 workflow against HB3VAR03 CIDRalpha1.4 (`cidra1-4-hb3var03-hb3`). Stage 3a builds and caches the antigen MSA and PDB templates once on CPU and verifies standalone antigen folding against crystal `8VDL` Chain C before any complexes are launched. Stage 3b injects that cached antigen alignment into all 38 binder-antigen complexes while keeping the de novo minibinder chain alignment-free across 3 random seeds and 5 diffusion samples per seed (15 predicted structures per complex).

## Target Construct and Residue Mapping to Crystal Structure 8VDL

We fold the 252-residue `cidra1-4-hb3var03-hb3` sequence from `pfemp1/data/variants/panel6.fasta` as Chain A (`inputs/target_cidra1_4.fasta`). This sequence spans HB3VAR03 residues 468 to 719, matching both the antigen construct expressed on the PepSeq array and the Latent-X design indexing (`lx_hotspots = {"A": ["188", "189", "199"]}`). By comparison, `SEQRES` Chain C in `pfemp1/data/8VDL.pdb` covers HB3VAR03 residues 567 to 719 followed by an 11-residue C-terminal Strep-tag (`RTGWSHPQFEK`), and the crystal coordinates resolve 76 of those residues across three internal loop gaps (591 to 613, 628 to 647, and 681 to 696). All 76 resolved `8VDL` Chain C residues match the 252-residue target without substitutions at a constant offset of `-467` (`AF3 Chain A = 8VDL Chain C - 467`), and all 31 residues of the EPCR-binding helix-kinked-helix motif (EB/EBS, 648 to 678) are resolved in `8VDL`.

| Structural feature | 8VDL Chain C numbering | AF3 Chain A numbering | Verified sequence / coverage |
|---|---|---|---|
| Upstream N-terminal construct tail | absent from crystal construct | 1 to 34 (HB3VAR03 468 to 501) | `PDCGVECK...KYEPPGD` (unstructured when free) |
| Folded CIDRalpha1.4 helical core | 567 to 719 (partial construct) | 35 to 252 (HB3VAR03 502 to 719) | `pLDDT` ~89 to 97 across core helices |
| Resolved crystal CA atoms | 575 to 709 (with 3 loop gaps) | 108 to 242 | 76/76 residues identical |
| EB/EBS helix-kinked-helix motif | 648 to 678 | 181 to 211 | `NDLFDSFFFQVIYKFNEGEAKWNELKENLKK` (31/31 resolved) |
| Design epitope window | 651 to 670 | 184 to 203 | `FDSFFFQVIYKFNEGEAKWN` |
| Core conserved hotspot triad | 655, 656, 666 | 188, 189, 199 | `F`, `F`, `E` |
| Fab C7 crystal contact epitope (`< 4.5 A`) | 652, 653, 655, 656, 657, 659, 660, 661, 666, 667, 669, 670, 673 | 185, 186, 188, 189, 190, 192, 193, 194, 199, 200, 202, 203, 206 | 13/13 contacts verified against `8VDL` Chains H and L |

## Template Cutoff and Lone-Antigen Quality Control

Crystal structure `8VDL` was released on October 9, 2024, which falls after Gemini's local AlphaFold3 PDB mirror cutoff of September 28, 2022 (`pdb_2022_09_28_mmcif_files.tar`). Consequently, AlphaFold3's default search does not use `8VDL` itself as a template and instead matches four pre-cutoff CIDRalpha1 structures (`4V3D` and `4V3E` covering 250 residues, plus `3C64` and `5LGD` covering 155 residues) alongside `2,335` unpaired and `2,744` paired MSA sequences. We kept that default pre-cutoff template set rather than supplying a custom `8VDL` template because `8VDL` Chain C is Fab-bound and missing 176 of the 252 construct residues. Across 15 standalone Chain A control folds in Stage 3a, the target folded to a median overall pLDDT of `93.5` (`96.6` across `EB/EBS` `648-678`), `1.41 A` CA-RMSD over all 76 resolved `8VDL` residues, and `1.22 A` CA-RMSD over the 31-residue `EB/EBS` pocket (`1.16 A` on `651-670`).

## Scripts, SLURM Jobs, and Tracked Outputs

All Python scripts use only the Python 3 standard library so they run identically on macOS and on Gemini. All SLURM jobs set `#SBATCH --no-requeue`, stage temporary files and compilation caches on node-local `/tmp`, and use Gemini's AlphaFold3 3.0.1 container (`/tgen_labs/altin/alphafold3/containers/alphafold_3.0.1.sif`).

| Stage | File | Where it runs | Purpose |
|---|---|---|---|
| Input prep | `scripts/prepare_inputs.py` | local CPU | Writes `inputs/target_cidra1_4.fasta`, `binders.csv`, and `manifest.csv` |
| Residue mapping | `scripts/verify_8vdl_mapping.py` | local CPU | Verifies `8VDL` Chain C alignment and writes `inputs/residue_map.json` |
| Stage 3a MSA | `hpc/stage3a_antigen_msa.sbatch` | Gemini `compute` (16 CPUs, 128 GB, 6 h) | Runs `--norun_inference` once for Chain A and checks alignment depth |
| Stage 3a QC fold | `hpc/stage3a_antigen_fold_qc.sbatch` | Gemini `gpu-a100` (1 GPU, 8 CPUs, 2 h) | Folds Chain A alone (3 seeds x 5 samples) and checks pLDDT and `8VDL` RMSD |
| Stage 3b JSON build | `scripts/build_stage3b_complex_jsons.py` | Gemini or local CPU | Injects cached Chain A MSA/templates and sets Chain B alignment-free |
| Stage 3b complexes | `hpc/stage3b_complex_array.sbatch` | Gemini `gpu-a100` (`--array=1-4%4`, 4 h) | Folds all 38 complexes (10 per task, 3 seeds x 5 diffusion samples) |
| Complex metrics | `scripts/analyze_callouts38_complexes.py` | Gemini or local CPU | Writes `callouts38_af3_summary.csv`, `callouts38_af3_all_samples.csv`, and `callouts38_af3_report.md` |
| Convergence & tail check | `scripts/cluster_binding_modes.py` | local CPU | Computes 15-sample pose convergence, per-residue `pLDDT`, and folded-core vs. upstream tail contacts |
| VMD alignment & PDF | `scripts/prep_vmd_complex.py`, `viz/build_callouts38_pdf.py` | local macOS (VMD + `tectonic`) | Aligns top CIFs onto `8VDL` Chain C, ray-traces scenes, and compiles `06_metrics/callouts38_8vdl_complex_panels.pdf` |

### Key Output Tables in `06_metrics/`

1. `06_metrics/callouts38_af3_summary.csv` (38 rows): one row per design sorted by global AlphaFold3 confidence rank, recording Chain A/B `pLDDT`, `EB/EBS` RMSD to `8VDL`, top and 15-sample `ipTM`, interface and hotspot `PAE`, heavy-atom distances to `F655`, `F656`, and `E666`, Fab C7 steric clashes, and median 15-sample pose RMSD.
2. `06_metrics/callouts38_af3_all_samples.csv` (570 rows): per-sample metrics across all 38 designs x 3 seeds x 5 diffusion samples.
3. `06_metrics/callouts38_binding_modes.csv` (38 rows): grouped by experimental PepSeq callout category (`Breadth >= 3/5`, `Top FC CIDRalpha1.4`, `Top FC CIDRalpha1.1`), adding worst-case 15-sample pose RMSD, 15-sample `3/3` triad counts, convergence classification, and heavy-atom residue contact counts separated into the folded CIDRalpha1.4 domain (`HB3VAR03 502-719`) versus the upstream N-terminal construct tail (`468-501`).

## Reproducing the Gemini Run and the Local Structure Report

On Gemini, run Stage 3a, verify `QC GATE: PASS` in `logs/stage3a_foldqc_*.out`, and then submit Stage 3b:

```bash
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/af3_callouts38_8vdl
mkdir -p logs

sbatch hpc/stage3a_antigen_msa.sbatch $(pwd)
# After Stage 3a MSA finishes:
sbatch hpc/stage3a_antigen_fold_qc.sbatch $(pwd)

# After QC GATE: PASS, build and validate the 38 paired complex JSONs:
python3 scripts/build_stage3b_complex_jsons.py \
    --antigen_data_json 05_af3/msa/cidra1-4-hb3var03-hb3__antigen/cidra1-4-hb3var03-hb3__antigen_data.json \
    --seeds 1 2 3
python3 scripts/build_stage3b_complex_jsons.py --validate_only

sbatch hpc/stage3b_complex_array.sbatch $(pwd)

# Once Stage 3b finishes:
python3 scripts/analyze_callouts38_complexes.py --af3_out_dir 05_af3/outputs/complexes --out_dir 06_metrics
python3 scripts/print_summary.py
```

Locally on macOS (after syncing the 38 top-ranked `*_model.cif` files into `../../_inbox/callouts38_8vdl_top_cifs/`), align all complexes onto `8VDL` Chain C, compute convergence and core/tail contacts, ray-trace the 38 VMD scenes, and compile the 11-page PDF report:

```bash
python3 scripts/prep_vmd_complex.py --all \
    --cif_dir ../../_inbox/callouts38_8vdl_top_cifs \
    --out_dir ../../_inbox/callouts38_8vdl_vmd/aligned_pdbs

python3 scripts/cluster_binding_modes.py

VMDDIR=/Applications/VMD.app/Contents/vmd2/lib \
STRIDE_BIN=/Applications/VMD.app/Contents/vmd2/lib/stride_MACOSXARM64 \
/Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64 \
    -dispdev text -e viz/render_all38_scenes.tcl \
    -args ../../_inbox/callouts38_8vdl_vmd/aligned_pdbs ../../_inbox/callouts38_8vdl_vmd/scenes_38 0.068

python3 viz/build_callouts38_pdf.py
```

## Summary of Results Across PepSeq Callout Categories

| PepSeq callout group | $n$ | Chain A med pLDDT | EB/EBS RMSD (A) | Med ipTM | Med triad PAE (A) | Triad 3/3 (`<4.5 A`) | Converged (15/15) | Med core / tail contacts |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `breadth_CIDRa1.4+>=3of5` | 18 | 92.5 | 1.21 | 0.91 | 1.1 | 18/18 | 17/18 | 17 / 10 |
| `topFC_CIDRa1.4` | 10 | 92.8 | 1.20 | 0.92 | 1.1 | 10/10 | 9/10 | 18 / 3 |
| `topFC_CIDRa1.1` | 10 | 92.1 | 1.24 | 0.84 | 1.9 | 8/10 | 6/10 | 14 / 12 |
| **All callouts** | **38** | **92.6** | **1.21** | **0.90** | **1.2** | **36/38** | **32/38** | **17 / 8** |

The first 34 residues of the 252-residue PepSeq construct (`Chain A 1-34`, `HB3VAR03 468-501`) lie upstream of the folded CIDRalpha1.4 domain (`502-719`) and float at `pLDDT 40-45` when uncontacted, rising in `pLDDT` only when AlphaFold3 packs that tail against the side of the minibinder (`r = +0.85` between tail contact count and tail `pLDDT`). Because residues 468 to 498 attach directly to the upstream DBLalpha domain on intact PfEMP1 rather than hanging free, `callouts38_binding_modes.csv` reports folded-domain contacts (`502-719`) separately from upstream tail contacts (`468-501`). Six converged designs, including 5-of-6-variant PepSeq breadth hit `DP4_14464` (`12` folded-core contacts, `0` tail contacts), sit entirely inside the folded cleft without touching the upstream tail, whereas `CIDRalpha1.1` pick `DP4_25800` makes `15` tail contacts and only `8` folded-domain contacts.
