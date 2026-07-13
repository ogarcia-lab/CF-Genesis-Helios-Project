# Broadly-acting minibinders against conserved PfEMP1 epitopes

*CF-Genesis / Helios project — TGen, Altin lab.*

Designing small de novo protein **minibinders** that target the **conserved, functionally
constrained hotspots** of **PfEMP1**, the hypervariable *Plasmodium falciparum* surface antigen
that drives severe malaria. PfEMP1 escapes immunity by antigenic variation, but the residues its
CIDR/DBL domains use to grip host endothelial receptors (EPCR, CD36, ICAM-1) *cannot* vary freely.
The hypothesis: binders aimed at those conserved hotspots can recognize **many PfEMP1 variants at
once** — broad, not variant-specific — and block cytoadherence.

Primary structural target: **8VDL** (HB3VAR03 CIDRα1.4 domain + C7 Fab; Reyes et al., *Nature*
2024). The conserved EPCR-binding epitope is 8VDL chain C residues **651–670**
(`FDSFFFQVIYKFNEGEAKWN`), with hotspots **F655 / F656 / E666**. Designs are generated (BindCraft /
RFdiffusion3+ProteinMPNN / Latent-X), validated by AlphaFold3, and screened in vitro at high
throughput via PepSeq.

## Start here

- **`manuscript/main.pdf` is the living lab notebook — read it top to bottom to get up to
  speed.** Each section is one iteration: what we tried, what we found, what it changed. It is
  kept current as work happens. (Build it with `cd manuscript && tectonic main.tex`.)
- New to git? See **`GIT_CHEATSHEET.md`** (and the printable `docs/git_cheatsheet.pdf`) — how to
  clone/pull/push this repo on your laptop or on Gemini.

## Current focus: the AF3 cross-variant breadth screen

The active question is *which designs are worth synthesizing for the wet assay.* We answer it by
**breadth**: fold each minibinder against a panel of PfEMP1 variants with AlphaFold3 and rank by
how many it is predicted to bind.

→ **`pfemp1/af3_breadth/`** — the self-contained pipeline (has its own detailed README).

- **Inputs:** 21,759 Latent-X designs that pass LX filters (`inputs/binders.csv`) × the **42 CIDR
  variant** panel (`inputs/variants/panel.fasta`, built from `pfemp1/data/variants/CIDR_panels.xlsx`).
- **Metric:** rank by the number of the 42 variants with AF3 interface **ipTM > 0.85**; take the
  top ~10,000 to fill the **DP4** PepSeq array.
- **Run on Gemini** (one command): `cd pfemp1/af3_breadth && ./submit_breadth.sh --go`
  (913,878 two-chain folds, self-emitting Slurm array). Then `extract_iptm.py` →
  `summarize_breadth.py` produce the ipTM matrix, breadth ranking, and DP4 pick list.
### Redundancy clustering of the designs

Separate from the breadth screen (and *not* part of the DP4 selection): minibinders are cheap to
generate and expensive to make in the lab, so before synthesising we collapse **near-identical**
designs and keep one representative per group. The designs have **no standalone coordinates** — LX
shipped sequences only (its `binder_file` column points at LX-side uploads we never received) — so
the only structures they have are the AF3 breadth-screen complexes, where **chain A = variant,
chain B = minibinder**. One representative chain B is extracted per binder, then clustered several
ways and the **consensus** is taken.

```bash
# one-time: the self-contained analysis env (numpy/scikit-learn + USalign/mmseqs/foldseek)
conda env create -f environment.yml          # creates env `helios`; the job activates it

cd pfemp1/af3_breadth && mkdir -p logs
sbatch hpc/cluster_structures.sbatch \
    /scratch/bneff/CF-Genesis-Helios-Project/pfemp1/af3_breadth/05_af3/outputs
```

Flow (`hpc/cluster_structures.sbatch`): `extract_binder_chains.py` (chain B + mean pLDDT per
binder) → **confidence gate** (`MIN_PLDDT`) → `build_distance_matrix.py` (all-vs-all **US-align**
TM + RMSD, and **MMseqs2** sequence identity — one shared matrix per view) → `cluster_redundancy.py`
(**DBSCAN / agglomerative / GROMOS / k-medoids** on each matrix, each saving a real-design **medoid
center** for slides) → `compare_clusterings.py` (cross-method + struct-vs-sequence agreement via
ARI, a **consensus** partition, and the **non-redundant representative list** = what to synthesise).
The redundancy cutoffs (`CUTOFF_TM`/`CUTOFF_RMSD`/`CUTOFF_SEQ`) are env knobs, read off the
nearest-neighbour histograms the matrix step prints — not guessed. **Scale:** US-align all-vs-all
is single-threaded/O(N²), fine for the ~5,200 folded so far; for the full 21,759 switch the
structural matrix to the foldseek fast path (`foldseek easy-cluster` + `summarize_clusters.py`).

## Repository layout

| Path | What it is |
|------|------------|
| `manuscript/` | The living lab notebook (`main.pdf` + `sections/*.tex`); build with `tectonic`. **The record of record.** |
| `pfemp1/af3_breadth/` | **Active:** the AF3 cross-variant breadth screen (emit → fold → extract → rank → DP4 list). See its README. |
| `pfemp1/data/8VDL.pdb` | The 8VDL crystal structure (target). |
| `pfemp1/data/lx/` | Latent-X design dump (raw zip gitignored; provenance + regen command in its README). |
| `pfemp1/data/variants/` | The CIDR variant panels (`CIDR_panels.xlsx` → panel42/30/6 FASTAs). |
| `pfemp1/run_pfemp1_scaffold.zip` | Self-contained RFD3→ProteinMPNN→AF3 scaffold pipeline for the epitope. |
| `pfemp1/*.pdf`, `*.docx` | Project rationale / outline documents. |
| `bindcraft_8vdl_example/` | A worked BindCraft run on 8VDL: design PDBs, metrics CSV, VMD viz (`minibinders.gif`). |
| `docs/`, `GIT_CHEATSHEET.md` | Beginner git guide (Markdown + printable PDF). |
| `CLAUDE.md` | Operating contract — how work is done in this repo (conventions, reproducibility rules). |

## Where the data lives (and what never comes home)

> **Code lives in git; data and runs live on `/tgen_labs`.** The repo holds no structures.

The lab-space clone on Gemini is the working copy — same repo, plus the run directories:

```
/tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/     <- git clone, runs live here
└── pfemp1/af3_breadth/
    ├── inputs/            binders.csv (21,759 designs) + variants/panel.fasta (42)   [in git, small]
    ├── 05_af3/            THE BIG ONE — one folder per fold, <binder>__<variant>/    [gitignored]
    │   ├── outputs/         ~914k folds at completion (~220k done); hundreds of GB
    │   └── inputs_manifest.csv   pred_id -> binder_id, variant_id  (the join key)
    ├── 06_metrics/        iptm_long.csv, breadth_matrix.csv, breadth_ranking.csv     [gitignored, but SMALL]
    └── 07_cluster/        per-binder PDBs + foldseek DBs, clusters_*.csv             [gitignored]
```

**The rule: big data stays on Gemini; small derived tables travel.** Structure files
(`*.cif`, `*.pdb`) and the run dirs (`05_af3/`, `06_metrics/`, `07_cluster/`, `logs/`) are
gitignored by default — the few canonical structures (`pfemp1/data/8VDL.pdb`, the BindCraft
example) are re-included explicitly at the bottom of `.gitignore`. Everything else is
*regenerable from code + the small inputs*, which is the point.

So: **never bulk-download `05_af3/outputs/`** — it is hundreds of thousands of folders and
hundreds of GB, and you would open ~none of it. Pull a handful of folds for a smoke test, run
the analysis on Gemini against the tree in place, and bring home only the CSVs
(`06_metrics/*.csv`, `07_cluster/clusters_*.csv` — kilobytes). Full instructions, including
which node to transfer through: **`pfemp1/af3_breadth/HANDLING_OUTPUTS.md`**.

## How we work here

- **Reproducible by construction.** Every number and figure is regenerable by a named script from
  written-down inputs; the producing command is recorded (`manuscript/figures/FIGURES.md`, the
  per-directory READMEs). Unconfirmed values are flagged `[verify]`.
- **Big data stays out of git.** Large structural outputs (CIF/PDB ensembles, AF3 outputs,
  parquet, the raw LX dump) live on `/tgen_labs` and are gitignored; only code, scripts, the
  manuscript, small canonical inputs, and provenance notes are committed.
- **Compute split.** Stage and analyze locally; run generation/folding (BindCraft, RFD3,
  AlphaFold3) on **Gemini** (Slurm). The production design-and-library pipeline is the upstream
  `epibind-experiments` repo on Gemini; this repo is the project's scaffold/exploration slice.
- **Shared repo etiquette.** This lives on the `ogarcia-lab` org and is worked by several people —
  pull before you start, and never force-push.

## Context & people

PI: **John Altin** (TGen). Target biology and the broadly inhibitory antibodies that motivate the
conserved-hotspot strategy are from **Reyes et al., *Nature* 636:182–189 (2024)**,
doi:[10.1038/s41586-024-08220-3](https://doi.org/10.1038/s41586-024-08220-3).
