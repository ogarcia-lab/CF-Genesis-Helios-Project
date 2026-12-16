# Five-System Explicit-Solvent GROMACS Pilot (`pfemp1/md/pilot5_20ns`)

This directory stages explicit-solvent NPT molecular dynamics pilots (20 ns per system at 300 K, 1 bar, 150 mM NaCl in `AMBER99SB-ILDN` / `TIP3P`) on Gemini to measure ensemble-averaged chemical interaction occupancies and construct-boundary dynamics across four PepSeq callout complexes and one multi-domain control.

For the full scientific rationale, experimental reference structures (`4V3D`, `8C3Y`, `8C44`), disulfide repair audit, `.mdp` parameter table, and benchmarking log template, see [`docs/MD_SETUP.md`](docs/MD_SETUP.md).

## Systems

The four 252-residue PepSeq CIDRalpha1.4 (`HB3VAR03 468-719`) complexes start from the converged MSA-backed AlphaFold3 predictions in `../../af3_callouts38_8vdl/05_af3/outputs/complexes/`:

1. [`DP4_15715__cidra1_4_pepseq_468_719/`](DP4_15715__cidra1_4_pepseq_468_719/README.md) (`DP4_15715`, `Top FC CIDRalpha1.4`, 58.8-fold, `alpha/beta` fold, 0 static tail contacts)
2. [`DP4_14464__cidra1_4_pepseq_468_719/`](DP4_14464__cidra1_4_pepseq_468_719/README.md) (`DP4_14464`, `Breadth >= 3/5`, 5 of 6 variants, `all-alpha`, 0 static tail contacts)
3. [`DP4_15527__cidra1_4_pepseq_468_719/`](DP4_15527__cidra1_4_pepseq_468_719/README.md) (`DP4_15527`, `Breadth >= 3/5`, `ipTM = 0.94`, `all-alpha`, 13 static tail contacts)
4. [`DP4_14487__cidra1_4_pepseq_468_719/`](DP4_14487__cidra1_4_pepseq_468_719/README.md) (`DP4_14487`, `Top FC CIDRalpha1.4`, 53.0-fold, `all-alpha`, zero cysteines, 0 static tail contacts)

The fifth system tests intact upstream domain context:

5. [`DP4_15715__hb3var03_native_1_719/`](DP4_15715__hb3var03_native_1_719/README.md) (`DP4_15715` bound to the 719-residue `HB3VAR03 1-719` `NTS-DBLalpha-CIDRalpha1.4` headgroup from UniProt `A0A0L7KL67`), folded first via two-stage MSA-backed AlphaFold3 (`af3_native/`) to verify open headgroup compatibility before GROMACS setup.

## Verified Disulfide and Gemini Container Safeguards

- **Gemini GROMACS invocation:** `module load Gromacs` defines an interactive shell alias `gmx` that does not expand in SLURM batch jobs. All `.sbatch` scripts load `singularity` via `hpc/gmx_env.sh` and execute `/packages/containers/Gromacs/ub22-2026gro.sif` directly (`--nv` on `gpu-a100`, omitted on CPU `compute` prep jobs).
- **Verified disulfide topology:** Experimental structures `4V3D` and `8C3Y` show five native disulfides in the folded CIDRalpha1.4 core (`C526-C614`, `C542-C553`, `C596-C608`, `C605-C719`, `C612-C710`). In our AlphaFold3 models, `DP4_15715` had `C605-C719` at `1.79 A` (below `specbond.dat`'s `1.80-2.20 A` window) and `DP4_15527` placed disordered `Chain A Cys3` (`HB3 C470`) `2.02 A` from `Chain B Cys102`. `scripts/prep_pdb_for_gmx.py` sets core disulfides to `2.03 A`, rotates non-disulfide cysteines away to `>= 2.70 A`, and verifies `pdb2gmx` `.itp` files (`5` Chain A `CYS2` pairs, `0` Chain B `CYS2` pairs).

## Running on Gemini

Sync the cluster checkout first (inside a `compute` shell or node where `/tgen_labs` is mounted):

```bash
cd /tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project
git fetch origin main && git merge --ff-only origin/main
cd pfemp1/md/pilot5_20ns
```

1. **Launch the 4 PepSeq MD systems** (Stage 1 CPU prep + EM, then Stage 2 GPU equilibration + 20 ns production + PBC export):

```bash
bash hpc/submit_pepseq4.sh
```

2. **Launch Stage 1 + Stage 2 AF3 for System 5 (`HB3VAR03 1-719` + `DP4_15715`)** in parallel while the 4 PepSeq MD jobs run:

```bash
MSA_JOB=$(sbatch --parsable af3_native/hpc/stage1_native_msa.sbatch $(pwd))
AF3_JOB=$(sbatch --parsable --dependency=afterok:${MSA_JOB} af3_native/hpc/stage2_native_complex.sbatch $(pwd))
echo "Native AF3 MSA=$MSA_JOB  Complex+QC=$AF3_JOB"
```

3. **Inspect `06_metrics/native_af3_qc.csv`** after `AF3_JOB` finishes, then run System 5 GROMACS prep and MD:

```bash
PREP5=$(sbatch --parsable hpc/md_native5_cpu.sbatch $(pwd))
GPU5=$(sbatch --parsable --dependency=afterok:${PREP5} hpc/md_native5_gpu.sbatch $(pwd))
echo "System 5 MD prep=$PREP5  gpu=$GPU5"
```

4. **Compute atom-level interaction occupancies and stability metrics** once trajectories finish:

```bash
python3 scripts/analyze_md_interactions.py
cat 06_metrics/md_interaction_report.md
```
