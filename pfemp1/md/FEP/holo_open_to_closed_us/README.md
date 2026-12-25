# 4D Pocket-Only Holo Umbrella Sampling (`pfemp1/md/FEP/holo_open_to_closed_us`)

This directory stages 21-window umbrella sampling along the converged apo STSM pocket pathway for intact `HB3VAR03 1-719` bound to `DP4_15715` (`Chain B`, `103 aa`).

## Why 4D Pocket-Only (Not 6D)

In `pilot5_20ns/DP4_15715__hb3var03_native_1_719` (`2-20 ns`), the four pocket CVs match the apo open basin (`w01`), while the two `NTS-DBLalpha` CVs sit `0.50-0.53 nm` wider because the minibinder sits directly between `DBLalpha` and the `CIDRalpha1.4` pocket (`4.88 A` mean, `3.59 A` minimum heavy-atom distance). Restraining all 6 CVs onto the apo string would push `DBLalpha` into `DP4_15715` starting at `w01`.

We therefore restrain only the **4 pocket CVs** (`coord1..4`) along `inputs/string_iter_16.csv` and log the two `DBLalpha` distances and two binder distances passively (`k = 0.0`):

1. `d_turn_ch3 = COM(A 659-664) -- COM(A 702-709)` (active, `k = __K_POCKET__`)
2. `d_ebsN_ch1 = COM(A 665-670) -- COM(A 573-580)` (active, `k = __K_POCKET__`)
3. `d_eb_ebsN  = COM(A 652-657) -- COM(A 665-670)` (active, `k = __K_POCKET__`)
4. `d_eb_ebsC  = COM(A 652-657) -- COM(A 672-677)` (active, `k = __K_POCKET__`)
5. `d_dbl_ch1  = COM(A 320-365) -- COM(A 573-580)` (passive monitor, `k = 0.0`)
6. `d_dbl_ch3  = COM(A 320-365) -- COM(A 702-709)` (passive monitor, `k = 0.0`)
7. `d_binder_eb  = COM(B 1-103) -- COM(A 652-657)` (passive monitor, `k = 0.0`)
8. `d_binder_dbl = COM(B 1-103) -- COM(A 320-365)` (passive monitor, `k = 0.0`)

## Workflow (Gemini SLURM)

1. Pull this repository update on Gemini.
2. Run sequential 21-window seeding (`200 ps` each at `k_pocket = 2000 kJ/mol/nm^2`, chaining `w01 -> w21` from `../../pilot5_20ns/DP4_15715__hb3var03_native_1_719/02-MD/prod.gro`):
   ```bash
   cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/pfemp1/md/FEP/holo_open_to_closed_us
   SEED=$(sbatch --parsable hpc/holo_seed_gpu.sbatch $(pwd))
   ```
3. Chain the 21-window production array (`10 ns` each at `k_pocket = 1000 kJ/mol/nm^2`, `%4` concurrent A100s, `6 hr` walltime per window):
   ```bash
   sbatch --dependency=afterok:$SEED hpc/holo_us_gpu.sbatch $(pwd)
   ```
4. Pull `02-windows/` and `logs/` locally and compare holo vs. apo on the shared 4D pocket arc length `s_4`:
   ```bash
   python3 scripts/analyze_holo_pmf.py \
     --string_csv inputs/string_iter_16.csv \
     --windows_dir /path/to/holo_02_windows \
     --apo_windows_dir /path/to/apo_05_string_us_windows \
     --out_dir /path/to/out
   ```

## Files

- `inputs/string_iter_16.csv`: copy of converged apo STSM centers (`pfemp1/md/FEP/apo_open_to_closed_us/06_metrics/stsm_string_iter_16.csv`).
- `scripts/build_holo_cv_index.py`: pure-Python stdlib two-chain `.gro` CA index builder (`719 + 103 aa`, handles `resnr` reset and wrapped atom numbers) and MDP stamper.
- `scripts/analyze_holo_pmf.py`: pure-Python stdlib 4D pocket String-TI and String-tube MBAR analyzer with passive monitor reporting and optional `--apo_windows_dir` projection.
- `mdp/holo_seed_200ps.mdp` & `mdp/holo_us_10ns.mdp`: NPT `300 K` / `1 bar` GROMACS templates with 4 active pocket restraints and 4 passive `k = 0.0` monitors.
- `hpc/gmx_env.sh`, `hpc/holo_seed_gpu.sbatch`, `hpc/holo_us_gpu.sbatch`: Singularity GROMACS 2026.3 SLURM scripts (`--no-requeue`).
