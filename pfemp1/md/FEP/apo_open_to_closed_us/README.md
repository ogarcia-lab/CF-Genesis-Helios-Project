# Apo PfEMP1 HB3VAR03 (`1-719`) Open-to-Closed Umbrella Sampling

## Scientific Objective and Thermodynamic Framing

Unbiased `50 ns` trajectories of apo `HB3VAR03 1-719` (`pfemp1/md/apo_hb3var03_1_719/`) established that both conformational basins of the `648-678` target pocket remain locally stable on tens-of-nanoseconds timescales, while the neighboring `NTS-DBLalpha` headgroup (`1-467`) relaxes inward toward the empty open pocket over `10-20 ns`. Because spontaneous barrier crossing between the open (`8VDL`-like) and closed (`8C3Y`-like) conformations is too slow for unbiased MD, we use steered MD followed by umbrella sampling along a physical reaction coordinate to measure the conformational free-energy difference $\Delta G_{\mathrm{conf}}^{\mathrm{apo}}(\mathrm{open} \to \mathrm{closed})$ and barrier height in explicit water at `300 K`.

## Formal Collective Variable Definition

Using our completed `50 ns` equilibrium ensembles, we define a low-distortion distance-difference coordinate $\xi_{\mathrm{epi}}$ across helical-turn `CA` centers of mass (`4-5` residues per group so harmonic restraints apply uniform torque without distorting single-residue dihedrals):

| Group / Coordinate | HB3VAR03 CA Selection | Equilibrium Open (`50 ns`) | Equilibrium Closed (`50 ns`) | Role |
| :--- | :--- | :--- | :--- | :--- |
| `d1` | `COM(654-657)` to `COM(674-678)` | `1.868 +/- 0.041 nm` | `1.261 +/- 0.030 nm` | First vs. second helix separation |
| `d2` | `COM(654-657)` to `COM(664-667)` | `1.218 +/- 0.054 nm` | `1.396 +/- 0.041 nm` | `F655/F656` to `E666` pocket width |
| **`xi_epi = d1 - d2`** | `pull-coord3` transformation | **`+0.650 +/- 0.061 nm`** | **`-0.136 +/- 0.050 nm`** | **Primary umbrella reaction coordinate** |
| `d3` | `COM(320-365)` to `COM(648-658)` | `2.397 +/- 0.098 nm` | `1.652 +/- 0.026 nm` | Steered in SMD; passive `k=0` monitor in US |

Separating the two basins by `~0.79 nm` (`~14` combined thermal standard deviations) with zero baseline overlap (`+0.450` to `+0.794 nm` open vs. `-0.363` to `-0.019 nm` closed) cleanly resolves the local helix rearrangement. During the `10 ns` SMD pulling pass (`mdp/smd_open_to_closed.mdp`), `d3` is also gently guided from `2.40 nm` toward `1.60 nm` (`k = 500 kJ/mol/nm^2`) so initial window configurations sit along the coupled headgroup closure path; during the `20` umbrella windows (`+0.750` to `-0.200 nm` in `0.050 nm` steps, `k = 2000 kJ/mol/nm^2`), `d3` is left completely unrestrained (`k = 0`) and logged as a diagnostic check for orthogonal slow-degree-of-freedom hysteresis.

## Simulation Budget and Execution on Gemini

All parameters reuse the verified `apo_open` topology (`159,898` atoms, `16` intramolecular disulfides, `AMBER99SB-ILDN` / `TIP3P`, `150 mM NaCl`) and equilibrated coordinates (`pfemp1/md/apo_hb3var03_1_719/hb3var03_1_719__apo_open`). Based on the observed `119.5 ns/day` `gpu-a100` throughput (`~2.0 hours` per `10 ns` trajectory), Stage 1 (`10 ns` SMD) runs inside a `4:00:00` single-GPU allocation, and Stage 2 runs `20 x 10 ns` windows throttled as `--array=1-20%4` (`~10 hours` total walltime across 4 concurrent GPUs). Each window draws fresh Maxwell-Boltzmann velocities at `300 K` (`gen_vel = yes`), and `scripts/analyze_us_wham.py` discards the first `2.0 ns` per window by default while reporting half-block PMF convergence.

Run Stage 1 (`10 ns` SMD) on Gemini first to generate `01-smd/smd_protein_101f.pdb` and the `20` window seeds (`02-windows/wXX/{init.gro,us.mdp}`) before launching Stage 2:

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/md/FEP/apo_open_to_closed_us
mkdir -p logs
sbatch hpc/us_stage1_smd_gpu.sbatch $(pwd)
```

After inspecting `01-smd/window_seed_times.csv`, `01-smd/smd_pullx.xvg`, and `01-smd/smd_protein_101f.pdb` in VMD, launch the `20` umbrella windows (`--array=1-20%4`):

```bash
sbatch hpc/us_stage2_windows_gpu.sbatch $(pwd)
```

Once Stage 2 completes, run WHAM and inspect convergence and `d3` relaxation diagnostics:

```bash
python3 scripts/analyze_us_wham.py \
    --windows_csv inputs/windows_20.csv \
    --windows_dir 02-windows \
    --out_dir 03-wham \
    --discard_ns 2.0
```
