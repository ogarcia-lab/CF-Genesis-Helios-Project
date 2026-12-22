# Apo PfEMP1 HB3VAR03 (`1-719`) Open-to-Closed Umbrella Sampling (`v2`)

## Scientific Objective and Evolution from v1 to v2

Unbiased `50 ns` trajectories of apo `HB3VAR03 1-719` (`pfemp1/md/apo_hb3var03_1_719/`) established that both conformational basins of the `648-678` binding motif remain locally stable on tens-of-nanoseconds timescales, while the neighboring `NTS-DBLalpha` domain (`1-467`) relaxes partway toward the open pocket over `10-20 ns`. Because spontaneous barrier crossing between the open (`8VDL`-like) and closed (`8C3Y`-like) conformations is too slow for unbiased MD, we use steered MD (SMD) followed by umbrella sampling to measure the conformational free-energy profile and barrier height in explicit water at `300 K`.

In our initial v1 SMD test (`_inbox/apo_us_smd/`), the reaction coordinate `xi_epi = d1 - d2` placed both distance components inside `648-678`, while coupling the `NTS-DBLalpha` guide directly onto residues `648-658`. Under pulling forces, the simulation satisfied the target change in `d1 - d2` by stretching the internal `654-657` to `664-667` spacing (`1.24` to `1.84 nm`) and breaking alpha-helical hydrogen bonds in `648-661`, rather than rotating the intact `EB/EBS` hairpin across the `CIDRalpha1.4` core (`Core_EB_RMSD` to closed stayed `7.75 A`). Version 2 anchors the hairpin center of mass against two rigid alpha-helical segments on opposite ends of the `CIDRalpha1.4` core so the pulling force acts strictly tangentially on the pocket without internal distortion.

## Formal Collective Variable Definition (`v2`)

Across frames `10-50 ns` of our equilibrium trajectories, the core-aligned `EB/EBS` hairpin (`655-668`, spanning `F655`, `F656`, and `E666`) translates tangentially by `12.6 A` across the face of the rigid `CIDRalpha1.4` core (`503-647`, `694-716`), moving toward core helix 3 (`702-709`, `98%/96%` helical) and away from core helix 1 (`573-580`, `93%/89%` helical). Pulling the center of mass of `655-668` applies an identical force vector to all `14` C-alpha atoms in that span, while `d_dbl_core` guides `NTS-DBLalpha` (`320-365`) relative to rigid helix 1 (`573-580`) instead of touching `648-678`:

| Group / Coordinate | HB3VAR03 CA Selection | Equilibrium Open (`10-50 ns`) | Equilibrium Closed (`10-50 ns`) | Role |
| :--- | :--- | :--- | :--- | :--- |
| `dA` (`coord1`) | `COM(655-668)` to `COM(702-709)` | `2.194 +/- 0.044 nm` | `1.635 +/- 0.036 nm` | Passive `x1` (core helix 3 distance) |
| `dB` (`coord2`) | `COM(655-668)` to `COM(573-580)` | `1.718 +/- 0.038 nm` | `2.252 +/- 0.036 nm` | Passive `x2` (core helix 1 distance) |
| **`xi_core = dA - dB`** | `coord3` transformation | **`+0.477 +/- 0.067 nm`** | **`-0.617 +/- 0.061 nm`** | **Primary umbrella reaction coordinate** |
| `d_dbl_core` (`coord4`) | `COM(320-365)` to `COM(573-580)` | `2.082 +/- 0.055 nm` | `1.496 +/- 0.021 nm` | Steered in SMD; passive `k=0` monitor in US |

This core-anchored coordinate separates the open and closed ensembles by `1.093 nm` (`12.0` combined thermal standard deviations) with zero baseline overlap. Stage 1 SMD (`mdp/smd_open_to_closed.mdp`) starts from the `50 ns` equilibrated open coordinate file (`hb3var03_1_719__apo_open/02-MD/prod.gro`, regenerating velocities without `-t prod.cpt` so `t = 0 ps`) where `xi_core = +0.586 nm` and `d_dbl_core = 2.047 nm`, steering `xi_core` at `-0.000150 nm/ps` (`k = 2000 kJ/mol/nm^2`) and `d_dbl_core` at `-0.000060 nm/ps` (`k = 500 kJ/mol/nm^2`) over `10 ns`. Stage 2 samples `20` evenly spaced windows (`inputs/windows_20.csv`) spanning `+0.600` down to `-0.730 nm` in `0.070 nm` steps at `k = 1200 kJ/mol/nm^2`, with `d_dbl_core` left completely unrestrained (`k = 0`) and logged across every window.

## Simulation Budget and Execution on Gemini

Stage 1 (`10 ns` SMD on `159,898` atoms) runs in `~2.1 hours` on one `gpu-a100` node (`113.8 ns/day` observed in v1, budgeted inside `4:00:00`), and Stage 2 runs `20 x 10 ns` windows throttled as `--array=1-20%4` (`~10.5 hours` total walltime across `4` concurrent GPUs). Before running v2 on Gemini, archive any earlier v1 `00-prep`, `01-smd`, and `02-windows` folders so `smd.tpr` skip guards do not reuse v1 files:

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/md/FEP/apo_open_to_closed_us
mkdir -p logs archive_v1
for d in 00-prep 01-smd 02-windows; do
    if [[ -e "${d}" ]]; then mv "${d}" "archive_v1/${d}_$(date +%Y%m%d_%H%M%S)"; fi
done
sbatch hpc/us_stage1_smd_gpu.sbatch $(pwd)
```

After Stage 1 completes, verify both visual motion in VMD (`01-smd/smd_protein_101f.pdb`) and quantitative closure and secondary-structure preservation with `scripts/check_smd_geometry.py` before launching Stage 2:

```bash
python3 scripts/check_smd_geometry.py \
    --smd_pdb 01-smd/smd_protein_101f.pdb \
    --open_ref ../../apo_hb3var03_1_719/hb3var03_1_719__apo_open/02-MD/prod_protein_251f.pdb \
    --closed_ref ../../apo_hb3var03_1_719/hb3var03_1_719__apo_closed/02-MD/prod_protein_251f.pdb \
    --out_csv 01-smd/smd_geometry_check.csv

sbatch hpc/us_stage2_windows_gpu.sbatch $(pwd)
```

Once all `20` umbrella windows finish, run log-space WHAM and inspect half-block convergence and orthogonal `d_dbl_core` relaxation:

```bash
python3 scripts/analyze_us_wham.py \
    --windows_csv inputs/windows_20.csv \
    --windows_dir 02-windows \
    --out_dir 03-wham \
    --discard_ns 2.0
```

## Manual-Seeded Umbrella Sampling and Staged String Method Plan (2026-12-22)

After the unrestrained 3-window smoke test (`w01`, `w11`, `w21`), both endpoints stayed inside their starting basins with intact `EBS` helices, while `w11` satisfied `s_epi` by bending `EBS` at residues `668-671` (`668->672`, `669->673`, `670->674`, and `674->678` opened within `200 ps`). Our current plan runs in two steps:

1. **First (active):** run the manual-seeded 21-window umbrella sampling (`manual_us_prep_cpu.sbatch` and `manual_us_prod_gpu.sbatch`) with gentle `flat-bottom` upper-bound restraints (`init = 0.38 nm`, `k = 1000.0 kJ mol^-1 nm^-2`) on those four `EBS` `O--N` hydrogen bonds (`coord8..11` in `mdp/manual_us_window_template.mdp`), testing `w11` first before launching the remaining windows.
2. **Follow-up if needed (staged):** run the 6D swarms-of-trajectories string method (`scripts/string_stsm.py`, `mdp/string_relax.mdp`, `mdp/string_swarm.mdp`, and `hpc/string_stsm_gpu.sbatch`) starting from the 21 prepared `em.gro` structures in `03-manual_us/windows/` without helical restraints to resolve the unbiased minimum free energy pathway.
