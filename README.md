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
