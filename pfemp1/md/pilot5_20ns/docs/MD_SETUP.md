# Explicit-Solvent Molecular Dynamics Setup and Rationale (`pfemp1/md/pilot5_20ns`)

This notebook documents the physical rationale, construct provenance, disulfide verification, GROMACS simulation parameters, and interaction analysis protocol for the five-system molecular dynamics (MD) pilot in `pfemp1/md/pilot5_20ns/`.

## 1. Scientific Motivation and Scope of the 20 ns Pilot

In `pfemp1/af3_callouts38_8vdl/`, AlphaFold3 models backed by evolutionary sequence alignments and pre-cutoff crystal templates placed 32 of the 38 PepSeq callout minibinders reproducibly onto the conserved `F655/F656/E666` pocket of HB3VAR03 CIDRalpha1.4 across 15 diffusion samples per complex. Those static structure predictions establish coarse geometric compatibility with the targeted binding site, yet they evaluate proteins in the absence of explicit solvent, 150 mM ionic screening, and thermal conformational entropy at 300 K. Consequently, a single AlphaFold3 snapshot cannot tell us whether an interface hydrogen bond or surface salt bridge remains populated in solution, nor whether contacts made to the cut N-terminal construct overhang reflect a stable interaction or an incidental placement of a disordered chain end.

Single 20 ns explicit-solvent NPT trajectories are scoped to resolve fast local chemistry and bound-state dynamics across those interfaces. Sidechain rotamer exchange, hydrophobic packing around `F655` and `F656`, solvent-screened salt bridges such as `K73-D652` in `DP4_15715`, water-mediated hydrogen bonds, and initial detachment of weak N-terminal overhang contacts relax on picosecond-to-nanosecond timescales. These 20 ns pilots will also provide direct walltime and `ns/day` throughput benchmarks on Gemini `gpu-a100` nodes for both the 355-residue PepSeq complexes and the 822-residue multi-domain complex before committing compute to multi-replica ensembles.

Equally important is stating what a 20 ns pilot does not measure. A 20 ns trajectory samples local fluctuations around the AlphaFold3 starting pose rather than global binding free energy $\Delta G$, unbinding rates, or slow inter-domain hinge transitions. If the 34-residue N-terminal overhang dissociates from a binder during 20 ns in explicit water, that observation provides direct physical evidence of an AlphaFold3 packing artifact; if that overhang stays attached over 20 ns, that only means it did not dissociate on a 20 ns timescale rather than proving it stabilizes binding thermodynamically.

## 2. Selected Systems (Five Total)

We selected four minibinders on the 252-residue PepSeq CIDRalpha1.4 construct (`HB3VAR03 468-719`) spanning both scaffold folds (`alpha/beta` and `all-alpha`) and both CIDRalpha1.4 selection categories (`Breadth >= 3/5` and `Top FC CIDRalpha1.4`), plus a fifth system placing our primary test binder onto the intact 719-residue `HB3VAR03` headgroup (`NTS-DBLalpha-CIDRalpha1.4`). Every PepSeq binder in this set converges across all 15 AlphaFold3 samples (`triad 3/3`, `min ipTM >= 0.85`, `max pose RMSD <= 1.75 A`), with zero internal cysteines in `DP4_14464` and `DP4_14487` and one cysteine each in `DP4_15715` (`C22`) and `DP4_15527` (`C102`).

| System Directory (`sys_id`) | Design | Selection Group | Fold | AF3 `ipTM` (min) | PepSeq `FC_CIDRa1.4` (`rank_FC`) | Static Core / Tail Contacts | Antigen Construct | Physical Question Tested |
|---|---|---|---|---|---|---|---|---|
| `DP4_15715__cidra1_4_pepseq_468_719` | `DP4_15715` | `topFC_CIDRa1.4` | `alpha/beta` | 0.900 (0.900) | 58.08 (58.8) | 20 / 0 | `HB3VAR03 468-719` (252 aa) | Persistence of `F655/F656` hydrophobic pocket, `K73-D652` salt bridge, and `Y89-E666` H-bond in 300 K water |
| `DP4_14464__cidra1_4_pepseq_468_719` | `DP4_14464` | `breadth_CIDRa1.4+>=3of5` | `all-alpha` | 0.890 (0.850) | 9.91 (10.5) | 12 / 0 | `HB3VAR03 468-719` (252 aa) | Whether our 5-of-6-variant `all-alpha` breadth hit shares the same chemical contact pattern on `D652/F655/F656/E666` |
| `DP4_15527__cidra1_4_pepseq_468_719` | `DP4_15527` | `breadth_CIDRa1.4+>=3of5` | `all-alpha` | 0.940 (0.940) | 9.05 (4.3) | 17 / 13 | `HB3VAR03 468-719` (252 aa) | Core pocket chemistry plus whether the 13 static N-terminal `468-501` tail contacts peel away in explicit solvent |
| `DP4_14487__cidra1_4_pepseq_468_719` | `DP4_14487` | `topFC_CIDRa1.4` | `all-alpha` | 0.930 (0.920) | 53.04 (53.8) | 18 / 0 | `HB3VAR03 468-719` (252 aa) | High-activity `all-alpha` comparator (`E666` salt bridge vs. `D652` H-bond) with zero cysteines in Chain B |
| `DP4_15715__hb3var03_native_1_719` | `DP4_15715` | `topFC_CIDRa1.4` | `alpha/beta` | Pending Stage 2 | 58.08 (58.8) | Folded via `af3_native/` | `HB3VAR03 1-719` (719 aa) | Whether intact upstream `NTS-DBLalpha` changes `DP4_15715` pocket contacts, loop geometry, or N-terminal linker motion |

## 3. Structural Provenance, Residue Numbering, and Experimental References

Sequence verification against UniProt `A0A0L7KL67` (`HB3VAR03` PfEMP1, *Plasmodium falciparum* isolate HB3, 2,927 aa) confirms that residues `468-719` match our 252-residue PepSeq target (`pfemp1/af3_callouts38_8vdl/inputs/target_cidra1_4.fasta`) at 100% sequence identity. All PepSeq AlphaFold3 models (`Chain A` positions `1-252`) therefore map to `HB3VAR03` numbering at offset `+467` (`HB3VAR03 = AF3 Chain A + 467`), placing key epitope positions `D652`, `F655`, `F656`, and `E666` at Chain A indices `185`, `188`, `189`, and `199`. For `DP4_15715__hb3var03_native_1_719`, `pfemp1/md/pilot5_20ns/af3_native/inputs/hb3var03_1_719.fasta` preserves residues `1-719` directly in native `HB3VAR03` numbering (`offset = 0`), while `scripts/analyze_md_interactions.py` converts all five trajectories onto unified `HB3VAR03` residue indices using the `hb3_offset` column in `inputs/systems_pepseq4.csv` and `inputs/system_native5.csv`.

Three experimental structures anchor our construct choices and boundary conditions:

1. **Crystal structure `4V3D` (HB3VAR03 CIDRalpha1.4 `468-718` bound to EPCR):** This crystal structure uses the exact upstream boundary of our PepSeq construct. Its first 31 residues (`468-498` in Chain A, `468-502` in Chain C) are completely absent from electron density, confirming experimentally that the `468-501` segment is disordered when separated from `DBLalpha`.
2. **Closed apo cryo-EM headstructure `8C3Y` (3.8 A, HB3VAR03 residues `8-1168`):** In the unbound headstructure, `NTS-DBLalpha` (`8-467`) packs back across the `CIDRalpha1.4` EPCR-binding site and shifts the `648-678` EB/EBS motif by `4.4 A` C-alpha RMSD relative to our complex models. Superposing our six top minibinder poses directly onto `8C3Y` produces `339` to `772` heavy-atom steric clashes (`< 2.5 A`) with `NTS-DBLalpha`, matching the occlusion seen for EPCR itself in the apo state.
3. **Open EPCR-bound cryo-EM headstructure `8C44` (3.2 A, HB3VAR03 residues `503-1203`):** When EPCR engages `CIDRalpha1.4`, `NTS-DBLalpha` moves away from the binding pocket (becoming unresolved in the cryo-EM map), `CIDRalpha1.4` (`503-716`) aligns to our AlphaFold3 complex models at `0.33` to `0.47 A` C-alpha RMSD across `648-678`, and the downstream `DBLbeta` domain (`740-1203`) clears all six candidate minibinders by `18.5` to `24.7 A` with zero steric clashes.

Because `NTS-DBLalpha` undergoes an open/closed transition upon receptor engagement and `8C44` lacks coordinates for `1-502`, we stage `DP4_15715__hb3var03_native_1_719` by first running two-stage MSA-backed AlphaFold3 on `HB3VAR03 1-719` + `DP4_15715` (`af3_native/`). After `af3_native/scripts/qc_native_af3.py` confirms that the predicted `1-719` headgroup adopts an open conformation without clashing against `DP4_15715` (`nts_dbla_clash_atoms_2_5A == 0`) while preserving `F655/F656/E666` contacts and `K73-D652` pairing, `hpc/md_native5_cpu.sbatch` passes that structure into GROMACS.

## 4. Disulfide Topology and Starting Structure Preparation

Crystal `4V3D` and cryo-EM `8C3Y` establish five conserved intramolecular disulfides within the folded CIDRalpha1.4 core (`502-719`): `C526-C614` (`A59-A147`), `C542-C553` (`A75-A86`), `C596-C608` (`A129-A141`), `C605-C719` (`A138-A252`), and `C612-C710` (`A145-A243`). The four cysteines in the cut N-terminal overhang (`C470, C474, C479, C489` = `A3, A7, A12, A22`) sit in a disordered segment where `C464-C363` and `C467-C340` connect across to `DBLalpha` in `8C3Y`, so they do not form a native intra-overhang pair in the isolated PepSeq fragment. Likewise, PepSeq IVTT expresses minibinders in a reducing bacterial cell-free extract, so minibinder cysteines (`C22` in `DP4_15715`, `C102` in `DP4_15527`) must stay reduced `CYS` thiols.

Raw AlphaFold3 output mmCIFs trigger two distinct topology failures if passed directly to `gmx pdb2gmx`:

1. GROMACS `specbond.dat` forms a `CYS2` disulfide when two `SG` atoms fall within `0.20 nm +/- 10%` (`1.80` to `2.20 A`). In `DP4_15715`, verified core disulfide `C605-C719` (`A138-A252`) sits at `1.79 A`, just below the lower threshold, so `pdb2gmx` would leave a core structural disulfide broken.
2. AlphaFold3 occasionally places non-bonded cysteines within `2.0 A` of one another, causing `pdb2gmx` to invent false crosslinks. Most critically, in `DP4_15527`, disordered `Chain A Cys3` (`HB3 C470`) sits `2.02 A` from `Chain B Cys102`, which would create a covalent inter-chain disulfide `[ intermolecular_interactions ]` bond locking the tail to the minibinder, while `A3-A22` (`1.88-1.99 A`) and `A7-A12` (`1.90-1.98 A`) sit inside the `specbond.dat` window on the cut overhang.

`scripts/prep_pdb_for_gmx.py` resolves both failures deterministically before `pdb2gmx`:

- **Core disulfides:** Any designated core disulfide outside `[1.90, 2.15] A` is adjusted symmetrically along its `SG-SG` axis to `2.03 A` (`DP4_15715` `A138-A252`: `1.79 -> 2.03 A`; `DP4_15527` `A138-A252`: `1.81 -> 2.03 A`).
- **Reduced free cysteines:** Any non-disulfide `SG-SG` pair closer than `2.60 A` is separated cleanly via rigid `chi2` rotation around the `CA-CB` bond axis (or `chi1` rotation if needed), preserving exact `CB-SG` bond length (`1.81` to `1.84 A`) and `CA-CB-SG` angle while moving `SG` away from clashes (`>= 2.75 A` between `SG` atoms, `>= 2.30 A` from all other heavy atoms). Local validation on the four PepSeq structures separated `DP4_15527` `B102-SG` from `A3` (`2.02 -> 4.73 A`), `A12-SG` from `A7` (`1.90-1.98 -> 4.61-4.63 A`), and `A22-SG` from `A3` (`1.88-1.99 -> 4.52-4.58 A`).
- **Topology audit:** Inside `hpc/md_prep_cpu.sbatch`, `prep_pdb_for_gmx.py verify_topol` parses `topol.top`, `topol_Protein_chain_A.itp`, and `topol_Protein_chain_B.itp` immediately after `pdb2gmx` and aborts if `Chain A` deviates from 5 `CYS2` pairs (10 residues), if `Chain B` contains any `CYS2`, or if `[ intermolecular_interactions ]` appears in `topol.top`. In `--mode native` (`hpc/md_native5_cpu.sbatch`), Chain A preserves all intramolecular disulfides detected below `2.40 A` (requiring all five core CIDR disulfides) while enforcing zero `CYS2` on Chain B and zero inter-chain disulfides.

## 5. GROMACS 2026.3 Simulation Protocol and Gemini Container Setup

On Gemini, `module load Gromacs` loads `Gromacs/2026.3-Container` only as an interactive shell alias (`alias gmx='singularity run --nv /packages/containers/Gromacs/ub22-2026gro.sif gmx'`), which bash does not expand in non-interactive SLURM batch scripts. All batch scripts therefore source `hpc/gmx_env.sh`, load `singularity`, and invoke `singularity exec` directly on `/packages/containers/Gromacs/ub22-2026gro.sif` with `-B /home,/scratch,/tgen_labs,/tmp` (`--nv` enabled only when `CUDA_VISIBLE_DEVICES` or a GPU partition is present).

Simulation settings follow Brandon's verified protein MD conventions (`FRESEAN-metadynamics` and `host-guest_bindingFE`), explicitly separating relaxation and production ensembles:

| Stage | Script / `.mdp` | Box, Force Field, and Solvent | Integrator / Constraints | Thermostat and Barostat | Cutoffs, Electrostatics, and GPU Flags | Output Saving |
|---|---|---|---|---|---|---|
| System Build (`00-prep`) | `hpc/md_prep_cpu.sbatch` (`compute`, 8 CPUs) | `AMBER99SB-ILDN`, `TIP3P`, dodecahedron `-d 1.2 nm`, `genion -neutral -conc 0.15` (150 mM NaCl) | `pdb2gmx -ignh`, two chains via `TER` | None | Verified 5 Chain A `CYS2` pairs, 0 Chain B `CYS2` | `prep.gro`, `topol.top` |
| Minimization (`01-em+equi/em`) | `mdp/em.mdp` (`compute`, 8 CPUs) | Same solvated box (`define = -DFLEXIBLE`) | Steepest descent, `nsteps = 5000`, `emtol = 1000.0` kJ/mol/nm, `emstep = 0.01` nm | `tcoupl = no`, `pcoupl = no` | Verlet, `rcoulomb = 1.0`, `rvdw = 1.0`, `PME` 0.12 nm / order 4, `DispCorr = EnerPres`, CPU `mdrun` | `em.gro` |
| Equilibration (`01-em+equi/equi`) | `mdp/equi.mdp` (`gpu-a100`, `--gres=gpu:1`, 8 CPUs) | Same box, heavy-atom restraints (`define = -DPOSRES`, `refcoord_scaling = com`) | Leap-frog `dt = 0.001` ps (1 fs), 200 ps (`200,000` steps), `LINCS h-bonds`, `gen_vel = yes` (`300 K`, `gen_seed = -1`) | `V-rescale` (`tau-t = 1.0` ps, `Protein` / `non-Protein` at 300 K), `C-rescale` (`tau-p = 2.0` ps, 1 bar) | Verlet 1.0 nm, PME 0.12 nm / order 4, `DispCorr = EnerPres`; `-nb gpu -pme gpu -bonded gpu` (no `-update gpu`) | `equi.gro`, `equi.cpt`, `equi.xtc` (every 5 ps) |
| Production (`02-MD`) | `mdp/prod_20ns.mdp` (`gpu-a100`, `--gres=gpu:1`, 8 CPUs) | Same box, unrestrained (`continuation = yes`, `-c equi.gro -t equi.cpt`) | Leap-frog `dt = 0.002` ps (2 fs), 20 ns (`10,000,000` steps), `LINCS h-bonds`, `gen_vel = no` | `Nose-Hoover` (`tau-t = 1.0` ps, 300 K), `Parrinello-Rahman` (`tau-p = 2.0` ps, 1 bar) | Verlet 1.0 nm, PME 0.12 nm / order 4, `DispCorr = EnerPres`; `-nb gpu -pme gpu -bonded gpu` (no `-update gpu`, required for `Nose-Hoover`/`Parrinello-Rahman`) | `prod.xtc` every 10 ps (`nstxout-compressed = 5000`, `nstxout = nstvout = 0`, 2,001 frames) |

## 6. Trajectory Imaging and Atom-Level Interaction Analysis

Because periodic boundary conditions can split a two-chain complex if centered across both chains together, `hpc/md_equi_prod_gpu.sbatch` and `hpc/md_native5_gpu.sbatch` first create an index group (`EB_EBS`) covering only the 31-residue `648-678` CIDRalpha1.4 binding helix (`ri 181-211` for PepSeq, `ri 648-678` for Native; unique to Chain A because Chain B is 103 residues). Running `gmx trjconv -pbc mol -center -ur compact` centered on `EB_EBS` keeps the antigen-minibinder interface unbroken in `02-MD/prod_protein_pbc.xtc`, and `-skip 10` exports a 201-frame protein trajectory (`02-MD/prod_protein_201f.pdb`, 100 ps per frame) for analysis and VMD inspection.

`scripts/analyze_md_interactions.py` reads `prod_protein_201f.pdb` across all completed systems, discards the initial 10% (`2 ns`, configurable via `--discard_frac`), aligns each frame onto `648-678` C-alpha atoms of frame 0 to compute binder C-alpha RMSD, tracks folded-core (`502-719`) versus upstream overhang (`468-501`) contacts between the first quarter and final quarter of the trajectory, and computes atom-level chemical occupancies per `HB3VAR03` target residue:

- **Hydrophobic carbon packing (`hydrophobic_occ`):** Carbon-to-carbon distance `< 4.2 A` restricted to nonpolar and aromatic sidechain carbons of `{ALA, VAL, LEU, ILE, MET, PHE, TRP, TYR, PRO}` (`TYR CZ` excluded), preventing polar-residue methylene stems such as `K47` from being misclassified as hydrophobic pocket contributors.
- **Oppositely charged salt bridges (`salt_bridge_occ`):** Distance `< 4.0 A` between `LYS NZ` / `ARG NE,NH1,NH2` (plus `HIP ND1,NE2` if protonated) and `ASP OD1,OD2` / `GLU OE1,OE2`.
- **Hydrogen-bond heavy-atom proxy (`hbond_sc_occ`, `hbond_bb_occ`):** Polar `N/O` to `N/O` distance `< 3.5 A` excluding oppositely charged salt-bridge atom pairs, split into sidechain-sidechain versus backbone-involving contacts. On `DP4_15715`, this atom-level separation cleanly distinguishes the `K73-NZ -- D652-OD2` (`2.62 A`) salt bridge and `Y89-OH -- E666-OE2` (`3.39 A`) sidechain H-bond from the `K47-O` backbone carbonyl contact near `E666`.

## 7. Gemini Execution and Benchmarking Log

Record Slurm job IDs, box sizes, and `Performance:` (`ns/day`) from `equi.log` and `prod.log` as runs complete on Gemini.

| System Directory (`sys_id`) | Prep Job ID | Solvated Atoms | GPU Job ID | Equilibration (`ns/day`) | Production (`ns/day`) | Key Outcome Notes |
|---|---|---|---|---|---|---|
| `DP4_15715__cidra1_4_pepseq_468_719` | pending | pending | pending | pending | pending | |
| `DP4_14464__cidra1_4_pepseq_468_719` | pending | pending | pending | pending | pending | |
| `DP4_15527__cidra1_4_pepseq_468_719` | pending | pending | pending | pending | pending | |
| `DP4_14487__cidra1_4_pepseq_468_719` | pending | pending | pending | pending | pending | |
| `DP4_15715__hb3var03_native_1_719` | pending | pending | pending | pending | pending | Pending `af3_native/` Stage 1/2 QC |
