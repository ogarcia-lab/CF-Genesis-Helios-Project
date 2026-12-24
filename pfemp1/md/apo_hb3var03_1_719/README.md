# Apo PfEMP1 HB3VAR03 Headgroup Molecular Dynamics (`1-719`)

## Scientific Question

AlphaFold3 predictions of intact HB3VAR03 `NTS-DBLalpha-CIDRalpha1.4` (`residues 1-719`) with `DP4_15715` sampled two distinct headgroup arrangements across seeds. In the closed arrangement matching cryo-EM structure `8C3Y`, the `648-678` binding helices lie straight and parallel (`CA(F655)-CA(E666) = 15.7 A`), and `NTS-DBLalpha` (`1-467`) sits `6.1-6.9 A` beside `F655` and `D652` where it would clash with an incoming minibinder. In the open arrangement matching `8VDL`, the `648-678` helices kink into the binding pocket (`CA(F655)-CA(E666) = 8.6 A`) while `NTS-DBLalpha` shifts by `11.7 A`.

Without a minibinder bound, we want to measure how mobile the `648-678` epitope helices, the `468-501` inter-domain linker, and the neighboring `NTS-DBLalpha` domain are at `300 K` in explicit water. Starting unrestrained trajectories from both conformational endpoints tests whether apo PfEMP1 relaxes toward one preferred basin on a `50 ns` timescale or maintains distinct local conformations in each state.

## Simulated Starting Configurations

We construct both apo systems by stripping Chain B (`DP4_15715`) from the unbroken `719`-residue AlphaFold3 predictions produced in `pfemp1/md/pilot5_20ns/af3_native`. Both endpoints share the exact same `16` intramolecular `SG-SG` disulfide pairs (`13` resolved in `8C3Y` plus `(72, 257)`, `(470, 489)`, and `(474, 479)` in unresolved loops) and carry zero free cysteines.

| System ID | Start State | Input AF3 Model | Starting `CA(F655)-CA(E666)` | Starting `D652` / `F655` Clearance | Est. Box Atoms |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `hb3var03_1_719__apo_closed` | Closed | `seed-3_sample-0` (`1.86 A` vs `8C3Y`) | `15.7 A` | `6.9 A` / `6.1 A` | ~178,000 |
| `hb3var03_1_719__apo_open` | Open | `seed-1_sample-0` (`1.19 A` EB/EBS vs `8VDL`) | `8.6 A` | `17.6 A` / `12.9 A` | ~195,000 |

## Simulation Protocol and Analysis

Each system is parameterized with `AMBER99SB-ILDN` and `TIP3P` water in a dodecahedral box (`1.2 nm` minimum solute-to-edge padding) neutralized with `150 mM NaCl`. Because AlphaFold3 models disulfide bonds `(605, 719)` and `(612, 710)` slightly short (`1.86-1.89 A`), `scripts/prep_apo_pdb.py` symmetrically adjusts those sulfur pairs to `2.03 A` before `gmx pdb2gmx` and verifies all `16` covalent disulfides in the resulting topology.

After steepest-descent energy minimization (`em.mdp`, `emtol = 1000 kJ/mol/nm`), Stage 2 runs `200 ps` of heavy-atom-restrained NPT equilibration (`equi.mdp`, `dt = 1 fs`, `V-rescale` `300 K`, `C-rescale` `1 bar`) followed by `50 ns` of unrestrained NPT production (`prod_50ns.mdp`, `dt = 2 fs`, `LINCS` H-bonds, `Nose-Hoover` `300 K`, `Parrinello-Rahman` `1 bar`, frames written every `20 ps`). On one `gpu-a100` node under `Gromacs/2026.3-Container`, `50 ns` for ~180k-195k atoms is budgeted inside a `16:00:00` `ashort` walltime limit.

Once both `prod_protein_251f.pdb` trajectories complete, `scripts/analyze_apo_dynamics.py` aligns onto the rigid `CIDRalpha1.4` core scaffold (`503-647`, `694-716`) and outputs time series of `CA(F655)-CA(E666)`, `648-678` local RMSD to open and closed endpoints, `NTS-DBLalpha` centroid shift, `D652`/`F655` clearance, and per-residue `CA` RMSF.

## Gemini Submission and Post-Processing

Run these commands on Gemini inside an interactive compute shell or login node after syncing the repository:

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/md/apo_hb3var03_1_719
bash hpc/submit_apo2.sh
```

After Stage 2 finishes, compute dynamic observables across both trajectories into `06_metrics/`:

```bash
python3 scripts/analyze_apo_dynamics.py \
    --closed_ref ../pilot5_20ns/af3_native/05_af3/outputs/complex/dp4-15715__hb3var03-1-719/seed-3_sample-0/model.cif \
    --open_ref   ../pilot5_20ns/af3_native/05_af3/outputs/complex/dp4-15715__hb3var03-1-719/seed-1_sample-0/model.cif \
    --traj apo_closed=hb3var03_1_719__apo_closed/02-MD/prod_protein_251f.pdb \
    --traj apo_open=hb3var03_1_719__apo_open/02-MD/prod_protein_251f.pdb \
    --out_dir 06_metrics
```

## Completed 50 ns Results (2026-12-17)

Both unrestrained `50 ns` trajectories completed cleanly (`251` frames each; source: `06_metrics/apo_summary.csv`). Neither state crossed to the opposite conformation on this timescale.

| Trajectory | `CA(F655)-CA(E666)` (A) | `EB/EBS` RMSD vs. Open (A) | `EB/EBS` RMSD vs. Closed (A) | `D652` / `F655` Clearance (A) | `NTS-DBLalpha` Shift vs. Start (A) | Linker `468-501` RMSD (A) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `apo_closed` | `14.87 +/- 0.39` (`t0 = 15.67`) | `3.95 +/- 0.11` | `0.77 +/- 0.12` | `7.04 +/- 0.46` / `6.27 +/- 0.37` | `2.77 +/- 1.18` | `2.23 +/- 0.37` |
| `apo_open` | `8.80 +/- 0.49` (`t0 = 8.96`) | `1.06 +/- 0.22` | `4.25 +/- 0.20` | `15.01 +/- 1.14` / `10.07 +/- 0.75` | `5.26 +/- 2.04` | `4.42 +/- 0.60` |

In the open state, `NTS-DBLalpha` drifted roughly `5.3 A` (mean) toward `CIDRalpha1.4` without closing the `EB/EBS` helices, motivating the enhanced-sampling open-to-closed transition study in `pfemp1/md/FEP/apo_open_to_closed_us/`.
