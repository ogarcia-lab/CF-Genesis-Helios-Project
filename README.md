# Broadly Acting Minibinders Against Conserved PfEMP1 Epitopes

CF-Genesis / Helios project at TGen (Altin lab).

This repository holds our computational design, structural validation, and assay-followup work on small de novo protein minibinders targeting conserved functional sites on *Plasmodium falciparum* erythrocyte membrane protein 1 (PfEMP1). Although PfEMP1 evades host immunity through extensive sequence variation, the surface residues its CIDR and DBL domains use to bind host endothelial receptors such as EPCR, CD36, and ICAM-1 are functionally constrained. Our working hypothesis is that minibinders directed at those conserved receptor-binding residues can recognize multiple PfEMP1 variants simultaneously and block cytoadherence across strains.

Our primary structural reference is crystal structure `8VDL` (HB3VAR03 CIDRalpha1.4 bound to broadly inhibitory human Fab C7; Reyes et al., *Nature* 2024, doi:[10.1038/s41586-024-08220-3](https://doi.org/10.1038/s41586-024-08220-3)). Within `8VDL` Chain C, the conserved EPCR-binding epitope spans residues 651 to 670 (`FDSFFFQVIYKFNEGEAKWN`) and centers on three required hotspot side chains: `F655`, `F656`, and `E666`. Candidate 103-residue minibinders are generated computationally (Latent-X, BindCraft, and RFdiffusion3 with ProteinMPNN), evaluated structurally with AlphaFold3 on the TGen Gemini cluster, and screened experimentally at scale with PepSeq.

## Orientation

The chronological record of the project lives in `manuscript/main.pdf` (source in `manuscript/sections/*.tex`, compiled locally with `cd manuscript && tectonic main.tex`). Read `manuscript/main.pdf` from top to bottom to see each experimental and computational iteration, what was tested, and what changed as a result. Lab members new to git can also consult `GIT_CHEATSHEET.md` (and `docs/git_cheatsheet.pdf`) for cloning, pulling, and syncing between a laptop and Gemini.

## Current Project State

Work in this repository currently spans six connected stages under `pfemp1/`.

### 1. PepSeq v2 Array Readout and the 38 Synthesis Callouts (`pfemp1/analysis_v2/`)

All 21,759 Latent-X minibinders passing initial generator filters were synthesized onto the DP4 PepSeq array and assayed against six CIDR variants (`panel6`). Because the assay captures Fc-tagged CIDR domains on protein-G beads, baselining against empty protein-G control wells leaves Fc-binding artifacts unsubtracted. John's v2 reanalysis (`pfemp1/analysis_v2/README.md`) baselines against 50 quality-controlled non-CIDR Fc-loaded channels instead, yielding 613 CIDRalpha1.4 binders at a decoy false discovery rate of 0.020, 18 cross-variant broad binders (`Breadth >= 3/5`), and 38 callout designs ordered for individual synthesis across three non-overlapping groups: 18 cross-variant breadth candidates, 10 top fold-change hits on CIDRalpha1.4, and 10 top fold-change hits on CIDRalpha1.1 (a variant that replaces all three `F655/F656/E666` hotspot side chains with `L/Y/K`).

### 2. MSA-Backed AlphaFold3 Complex Validation of the 38 Callouts (`pfemp1/af3_callouts38_8vdl/`)

Our first post-assay AlphaFold3 run on the 38 callouts (`pfemp1/af3_callouts38/`) ran in single-sequence mode (`--norun_data_pipeline`) on both chains, which left the 103-residue de novo minibinders folded (median pLDDT 84) while starving the natural 252-residue CIDRalpha1.4 antigen of its evolutionary alignment (median pLDDT 36 to 40). The updated two-stage pipeline in `pfemp1/af3_callouts38_8vdl/` runs AlphaFold3's sequence and template search once on CPU for the 252-residue HB3VAR03 CIDRalpha1.4 target (`cidra1-4-hb3var03-hb3`), verifies standalone antigen folding against crystal `8VDL` Chain C (1.22 A backbone RMSD over the 31-residue `648-678` EB/EBS motif, median pocket pLDDT 96.6), and folds all 38 complexes across 3 seeds and 5 diffusion samples per seed while keeping the de novo minibinders alignment-free.

Across those 15 samples per complex, all 38 top-ranked models dock into the Fab C7 site, 36 of 38 contact all three `F655/F656/E666` hotspot side chains (`< 4.5 A`), and 32 of 38 converge onto a single reproducible pose (`17/18` breadth, `9/10` top-FC CIDRalpha1.4, and `6/10` top-FC CIDRalpha1.1). Because the first 34 residues of the 252-residue PepSeq construct (`HB3VAR03 468-501`) lie upstream of the folded CIDRalpha1.4 core (`502-719`) and connect to the DBLalpha domain on intact PfEMP1, `scripts/cluster_binding_modes.py` and `viz/build_callouts38_pdf.py` separate contacts on the folded core from contacts on that upstream tail. Summary tables live in `pfemp1/af3_callouts38_8vdl/06_metrics/`.

### 3. Cross-Variant Breadth Screen and Redundancy Clustering (`pfemp1/af3_breadth/`)

The broader computational screen in `pfemp1/af3_breadth/` pairs the 21,759 passing Latent-X minibinders against the 42-variant CIDR breadth panel (`pfemp1/data/variants/CIDR_panels.xlsx`, 913,878 two-chain pairs; parked at ~222,000 folds on durable lab storage). That directory also contains the per-variant hotspot-contact screen (`hotspot_contact_screen.py`) and the sequence-and-structure redundancy clustering pipeline (`US-align` and `MMseqs2` across DBSCAN, agglomerative, GROMOS, and k-medoids clustering; note that future full-domain CIDR folding jobs should inject cached antigen MSAs rather than running single-sequence on Chain A).

### 4. Explicit-Solvent MD of Lead Complexes and Apo Headgroup (`pfemp1/md/pilot5_20ns/`, `pfemp1/md/apo_hb3var03_1_719/`)

To test whether predicted interface contacts persist in explicit water at 300 K with 150 mM NaCl, `pfemp1/md/pilot5_20ns/` runs 20 ns `AMBER99SB-ILDN`/`TIP3P` trajectories on four converged callouts (`DP4_15715`, `DP4_14464`, `DP4_15527`, `DP4_14487`) plus `DP4_15715` on the intact 719-residue `HB3VAR03` headgroup. In `pfemp1/md/apo_hb3var03_1_719/`, unrestrained 50 ns trajectories started from the open (`8VDL`-like) and closed (`8C3Y`-like) apo `HB3VAR03 1-719` conformations confirm that both basins remain locally stable on tens-of-nanoseconds timescales without spontaneous crossing.

### 5. Apo Open-to-Closed Umbrella Sampling and 6D String Method (`pfemp1/md/FEP/apo_open_to_closed_us/`)

Using 21 manually seeded windows with gentle flat-bottom restraints on four `EBS` alpha-helical hydrogen bonds (`668-678`), log-space WHAM resolves a two-basin 1D profile at 300 K with an open minimum at `s_epi = -0.763 nm`, a barrier of `26.23 kJ/mol` at `+0.188 nm`, and a closed minimum at `+0.863 nm` (`+12.44 kJ/mol`; integrated open-to-closed free energy `+13.46 +/- 3.16 kJ/mol`). All 16 iterations of the 6D swarms-of-trajectories string method completed cleanly (`stsm_iter1_16_convergence.csv`, `stsm_string_iter_16.csv`), lowering path drift from `0.123` to `0.065 nm` (`rms_shift = 0.026 nm`) and removing the `NTS-DBLalpha` jump seen in window `w12` of the 1D scan; follow-up 21-window 6D umbrella sampling along `iter 16` (`hpc/string_us_gpu.sbatch`) is staged for Gemini.

### 6. Single-Site Alchemical RBFE Optimization on `DP4_14464` (`pfemp1/md/FEP/single_site_rbfe/`)

To evaluate whether single point mutations can tighten affinity on our broadest callout (`DP4_14464`) while staying charge-neutral across variants, `pfemp1/md/FEP/single_site_rbfe/` stages `pmx-2.1` `AMBER99SB*-ILDN` hybrid topologies on the trimmed `HB3VAR03 502-719` core across 16 equilibrium lambda windows (`5 ns` per leg, analyzed with `gmx bar` and trapezoidal TI). The first set tests `S94A` (negative control), `T87N`, and `L50Y`; all six prep builds passed topology audits and GPU production (`42031956`) is running on Gemini.

## Repository Layout

| Path | Contents |
|------|----------|
| `manuscript/` | Living project log (`main.pdf` compiled from `sections/*.tex` via `tectonic`) and figure provenance (`figures/FIGURES.md`). |
| `pfemp1/analysis_v2/` | John's v2 PepSeq array reanalysis (Fc-matched baseline, 613 CIDRalpha1.4 binders, 38 synthesis callouts, 18 breadth hits). |
| `pfemp1/af3_callouts38_8vdl/` | Two-stage MSA-backed AlphaFold3 complex pipeline, summary CSVs (`06_metrics/`), and VMD/LaTeX report generator for the 38 callouts. |
| `pfemp1/af3_callouts38/` | Earlier October single-sequence complex run across `panel6` (superseded on CIDRalpha1.4 by `af3_callouts38_8vdl/`). |
| `pfemp1/af3_antigen_check/` | Controlled single-sequence vs. MSA-enabled lone-antigen diagnostic across `panel6`. |
| `pfemp1/af3_breadth/` | Cross-variant AlphaFold3 breadth screen (`21,759 x 42`), redundancy clustering, and hotspot-contact mapping. |
| `pfemp1/md/pilot5_20ns/` | 20 ns explicit-solvent GROMACS MD pilot on four PepSeq leads plus native `HB3VAR03 1-719` + `DP4_15715`, with chemical interaction tables (`06_metrics/`). |
| `pfemp1/md/apo_hb3var03_1_719/` | 50 ns explicit-solvent MD of apo `HB3VAR03 1-719` started from open and closed states (`06_metrics/apo_summary.csv`). |
| `pfemp1/md/FEP/apo_open_to_closed_us/` | 21-window flat-bottom umbrella sampling/WHAM and 6D swarms-of-trajectories string method for apo headgroup opening (`06_metrics/`). |
| `pfemp1/md/FEP/single_site_rbfe/` | `pmx` + GROMACS 2026.3 single-site RBFE pipeline optimizing broad binder `DP4_14464` (`S94A`, `T87N`, `L50Y`). |
| `pfemp1/data/` | Crystal reference `8VDL.pdb`, CIDR variant panels (`variants/`), and Latent-X input metadata (`lx/`). |
| `bindcraft_8vdl_example/` | Worked BindCraft example on `8VDL` with design PDBs, Rosetta/AF2 metrics CSV, and VMD scripts (`minibinders.gif`). |
| `GIT_CHEATSHEET.md`, `docs/` | Git guide for lab members plus clustering and knowledge-graph notes. |
| `CLAUDE.md`, `AGENTS.md` | Operating rules, reproducibility requirements, and settled empirical findings for coding agents. |

## Data Storage and Cluster Rules

Code, scripts, small input manifests, and summary CSVs live in git, whereas large structural outputs (`*.cif`, `*.pdb`, raw AlphaFold3 run trees, and large count matrices) stay on Gemini under `/tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/` and are gitignored. Never bulk-download `05_af3/outputs/` onto a local machine; run post-processing scripts against the output tree on Gemini (or pull only top-ranked models into gitignored `_inbox/` staging when rendering local structure figures) and commit only the resulting compact CSV tables. Full transfer details live in `pfemp1/af3_breadth/HANDLING_OUTPUTS.md`.

Every number and figure in this repository should be regenerable from a committed script and recorded command. Because this repository is shared across the lab on `ogarcia-lab`, always pull with fast-forward (`git pull --ff-only`) before starting new work and never force-push `main`.
