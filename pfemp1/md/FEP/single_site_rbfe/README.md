# Single-Site Alchemical RBFE Pipeline (`DP4_14464`)

This directory stages a charge-neutral single-site relative binding free energy (RBFE) workflow to optimize our broadest PepSeq binder, `DP4_14464` (`FC_CIDRa1.4 = 9.91`, `FC_CIDRa1.1 = 11.22`, `3.14-4.90` across the other four `panel6` variants, `0` cysteines, and `0.0` contacts to the upstream `468-501` construct tail across `20 ns` of explicit-solvent MD).

## Thermodynamic Cycle

For each single-site mutation ($\mathrm{WT} \to \mathrm{mut}$), we compute the alchemical free-energy change in two explicit-solvent legs (`free` 103-aa minibinder vs. `complex` 321-aa trimmed core `HB3VAR03 502-719` + minibinder):

$$\Delta\Delta G_{\mathrm{bind}} = \Delta G_{\mathrm{complex}}(\mathrm{WT} \to \mathrm{mut}) - \Delta G_{\mathrm{free}}(\mathrm{WT} \to \mathrm{mut})$$

Negative $\Delta\Delta G_{\mathrm{bind}}$ values predict tighter binding to the open `CIDRalpha1.4` pocket.

## Starting Structure Provenance

`scripts/extract_start_pdb.py` selects the interface medoid frame from frames `20..200` (`2-20 ns`) of `_inbox/md_trajs/pilot5_20ns/DP4_14464__cidra1_4_pepseq_468_719/02-MD/prod_protein_201f.pdb` (filtered for all 5 core CIDR disulfides in `[1.90, 2.15] A` and `B:S94.OG -- A:F656.N <= 3.5 A`, superposed on `EB/EBS 648-678` CA atoms). Chain A is trimmed to the folded `HB3VAR03 502-719` core (renumbered `+467` from PepSeq indices `35..252`) to drop the disordered `468-501` tail that makes zero contacts with `DP4_14464`, reducing box volume without altering the interface.

- `inputs/dp4_14464_core_start.pdb`: `Chain A` (`HB3VAR03 502-719`, 5 core disulfides) + `Chain B` (`1-103`, 0 cysteines).
- `inputs/dp4_14464_free_start.pdb`: `Chain B` (`1-103`, 0 cysteines).

## Mutation Set (`inputs/mutations.csv`)

All three mutations are charge-neutral ($\Delta q = 0$) to avoid finite-size PME charge-correction artifacts:

| `mut_id` | Role | Hypothesis |
|---|---|---|
| `S94A` | Negative control | Removes the 100%-occupied `S94.OG` hydrogen bonds to `F656.N` and `Q657.OE1`; must yield positive $\Delta\Delta G_{\mathrm{bind}}$ to validate the cycle. |
| `T87N` | Affinity + breadth | Extends a neutral amide across the `~5.2 A` gap toward conserved `D652` (and `E652`/`Y652` in other `panel6` variants). |
| `L50Y` | Affinity + polar | Adds aromatic packing onto `F655/F656/I659` and a neutral phenolic `-OH` aimed toward `E666`. |

## Protocol Details (GROMACS 2026.3 + `pmx`)

- **Hybrid topologies (`hpc/rbfe_prep_cpu.sbatch`):** Uses `pmx` (`deGrootLab/pmx@develop`) with its `AMBER99SB*-ILDN` mutated force field (`amber99sb-star-ildn-mut.ff` / `amber99sbstar-ildn-mut.ff`). `pdb2gmx` is invoked *without* `-ignh` after `pmx mutate` so dummy hydrogens are preserved. `scripts/build_hybrid_pmx.py verify_topol` asserts 5 Chain A disulfides, 0 Chain B disulfides, zero `[ intermolecular_interactions ]`, 1 hybrid residue with `DUM_*` atoms, and `|qA - qB| < 1e-3`.
- **Equilibrium lambda schedule (`mdp/`):** 16 windows (`0.00, 0.05, 0.10, 0.16, 0.23, 0.30, 0.38, 0.46, 0.54, 0.62, 0.70, 0.77, 0.84, 0.90, 0.95, 1.00`), Beutler soft-core (`sc-alpha = 0.5`, `sc-power = 1`, `sc-sigma = 0.3`, `sc-coul = yes`), stochastic dynamics (`integrator = sd`, `tau-t = 2.0 ps`, `300 K`), `C-rescale` barostat (`1 bar`), `constraints = all-bonds` (`lincs_iter = 2`, `lincs_order = 6`).
- **Sampling per window:** steepest-descent EM (CPU), `100 ps` restrained NPT equilibration (`dt = 1 fs`), and `5 ns` unrestrained NPT production (`dt = 2 fs`, `calc-lambda-neighbors = -1`, `nstdhdl = 100`). No `-update gpu` flag is passed alongside `free-energy = yes`.
- **Analysis:** `hpc/rbfe_windows_gpu.sbatch` runs `gmx bar -b 1000` per leg and exports 21-frame PBC-centered endpoint PDBs (`wt_lam00_21f.pdb`, `mut_lam15_21f.pdb`). `scripts/analyze_rbfe.py` cross-checks `gmx bar` against trapezoidal TI (`full`, `h1`, `h2` blocks) and outputs `rbfe_summary.csv` and `rbfe_report.md`.

## One-Time Setup and Execution on Gemini

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/md/FEP/single_site_rbfe
bash hpc/install_pmx_env.sh
```

```bash
mkdir -p logs
PREP=$(sbatch --parsable hpc/rbfe_prep_cpu.sbatch $(pwd))
echo "PREP=$PREP"
sbatch --dependency=afterok:$PREP hpc/rbfe_windows_gpu.sbatch $(pwd)
```

To analyze pulled results locally (pure Python 3 stdlib):

```bash
python3 pfemp1/md/FEP/single_site_rbfe/scripts/analyze_rbfe.py --root _inbox/single_site_rbfe/runs
```

## Round 2 (`mutations_r2.csv`, 18 Windows, `runs_r2/`)

Informed by Round 1 (`S94A +3.19/+3.39`, `T87N -0.44/-0.82` with endpoint overlap gap, `L50Y +1.09/+0.89` with backbone pushback) and the three-way target/binder/RBFE consensus debate:

| `mut_id` | Role | Hypothesis |
|---|---|---|
| `N97L` | Desolvation + breadth | Exact branched isostere stripping the `#1` buried unsatisfied polar (`-17.8 A^2` SASA, `6%` inter-HB); decouples `B:97` from variable `Q657` next to `100%` aromatic `F656`. |
| `L50M` | Hydrophobic core | Non-planar flexible `Met` closing `F655` (`39% -> 80%`) and `I659` (`59% -> 95%`, `100% I/M` `panel6`) without `L50Y` ring pushback. |
| `L90Q` | Polar EB N-cap | Pre-organized amide H-bond (`Q90.NE2` oriented toward `A:N648.O` by `scripts/orient_amide_pmx.py`) to the free `100%`-invariant `N648.O` acceptor plus `D652`/`S653`. |

- **18-window lambda schedule (`mdp/fep_*_18w_template.mdp`):** Inserts `0.02` and `0.98` endpoints (`0.00, 0.02, 0.05, ..., 0.95, 0.98, 1.00`) to tighten endpoint BAR overlap; exports `wt_lam00_21f.pdb` and `mut_lam17_21f.pdb`.
- **Pre-stage orientation check (`scripts/orient_amide_pmx.py`):** Called automatically during `L90Q/complex` prep after `pmx mutate` (before `pdb2gmx`) to rotate the Gln amide `180 deg` around `CG -> CD` if `OE1` sits closer to `A:N648.O` than `NE2`.
- **SLURM scripts:** `hpc/rbfe_r2_prep_cpu.sbatch` and `hpc/rbfe_r2_windows_gpu.sbatch` (`-t 24:00:00`, `--array=1-6%3` so `holo_us %4` + `rbfe_r2 %3` stays at `<= 7` concurrent A100s). `scripts/analyze_rbfe.py` auto-detects `18` windows when `lam17/dhdl.xvg` exists.

## Sequential Double-Mutant Leg (`mutations_combo.csv`, `runs_combo/`)

To measure the exact relative binding free energy $\Delta\Delta G_{\mathrm{bind}}(\mathrm{WT} \to \mathrm{L50M+T87N})$ and check additivity/epistasis without mutating two sites simultaneously:

$$\Delta\Delta G_{\mathrm{bind}}(\mathrm{WT} \to \mathrm{L50M+T87N}) = \Delta\Delta G_{\mathrm{bind}}(\mathrm{WT} \to \mathrm{L50M}) + \Delta\Delta G_{\mathrm{bind}}(\mathrm{L50M} \to \mathrm{L50M+T87N})$$

- **Starting PDBs (`scripts/extract_l50m_start_pdb.py`):** Frame `20` (`t = 5.00 ns`) of `runs_r2/L50M/complex/mut_lam17_21f.pdb` converted to standard `MET` at `B:50` (`CD1 -> SD`, `DCE -> CE`, dummy `CD2` dropped, all hydrogens stripped so `pdb2gmx -ignh` rebuilds them cleanly): `inputs/dp4_14464_L50M_core_start.pdb` and `inputs/dp4_14464_L50M_free_start.pdb`.
- **SLURM scripts:** `hpc/rbfe_combo_prep_cpu.sbatch` (`--array=1-2%2`, includes automatic `L90Q` amide-orientation hook for future `L50M_L90Q` additions) and `hpc/rbfe_combo_windows_gpu.sbatch` (`18` windows, `-t 24:00:00`, `--array=1-2%2`). Additional legs (`L50M_L90Q`, `L50M_N97L`) can be appended directly to `inputs/mutations_combo.csv`.
