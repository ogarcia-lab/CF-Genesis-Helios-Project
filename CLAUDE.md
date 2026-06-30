# CLAUDE.md — minibinder operating contract

Loaded at the start of every Claude Code session in this repo. This defines *how* to work
here. For *what* the project is and where it stands, read `manuscript/main.pdf` (the living
record). This project is a sibling of `../episcaf/` and `../bcell_epitope/` and inherits their
operating discipline; this file is the project-specific layer.

## The project, in one paragraph
Design small de novo protein **minibinders** against **conserved functional hotspots of
PfEMP1**, the hypervariable *Plasmodium falciparum* surface antigen displayed on infected red
blood cells. PfEMP1 evades immunity through antigenic variation, but the residues its CIDR/DBL
domains use to engage host endothelial receptors (EPCR, CD36, ICAM-1) are functionally
constrained. The hypothesis: binders aimed at those conserved hotspots can recognize many
PfEMP1 variants at once — broad, not variant-specific. Primary structural target is **8VDL**
(HB3VAR03 CIDRα1.4 domain + C7 Fab); the conserved EPCR-binding epitope is 8VDL chain C resids
**651–670** (`FDSFFFQVIYKFNEGEAKWN`). Designs are generated (BindCraft / RFdiffusion3+ProteinMPNN
/ Latent-X), validated by AlphaFold3 refolding, and screened in vitro at high throughput via
PepSeq. This local repo is a personal scaffold/exploration slice; the production pipeline is the
upstream `epibind-experiments` repo on Gemini (`/tgen_labs/altin/alphafold3/workspace/`). PI:
John Altin.

## Who you're working with
Brandon Neff — PhD computational chemistry (2025), MD specialist, domain expert. Do not simplify
the science or hide methodological choices. Surface every consequential decision (target epitope,
hotspot residues, generator settings, filters, thresholds, seeds) for sign-off; a house default
is a starting point, never a silent choice.

## How to work here (the contract)
- **One step at a time.** One change, verified, then the next. Don't batch unrelated changes
  into a single response or commit.
- **Reproducible by construction.** Every number and figure must be regenerable by a named
  script from written-down inputs. Make a figure → commit its script and record the exact
  command in `manuscript/figures/FIGURES.md`. Every number traces to a file or command.
- **Verify against data, not memory.** Residue ids, chains, sequences, CSV columns, metric
  values — read them from the actual files and show the command. Never invent them. Mark
  anything not yet confirmed `[verify]`.
- **No silent choices.** Never invent column names, paths, or thresholds. If something is
  unknown, look it up in the data or ask — don't paper over it.
- **The manuscript is the living record — document autonomously as we go.** `manuscript/` is read
  top-to-bottom: each section is one iteration — what we tried, what we found, what it changed.
  *Without being asked*, whenever we do something consequential, get a meaningful result, or make a
  decision, record it the **same session**: append a dated **run-log** entry (the chronological
  trail — keep superseded entries and add a "superseded — see below" pointer rather than deleting),
  and update **Methods** so it always reflects current state (Methods = now; run log = history).
  When a result or figure changes, update the section text, the figure, and the producing command
  together, and rebuild `main.pdf`. Keep it in Brandon's voice; every number traces to a file or
  command; flag unconfirmed values `[verify]`. Surface the update, don't wait to be told.
- **Plan before large or destructive actions.** Use plan mode for multi-file changes, refactors,
  or anything touching data. Never `rsync --delete` toward `/tgen_labs`; never `git init` inside
  a data directory.
- **Mind the epitope numbering.** The 8VDL epitope is indexed two ways across artifacts: the
  BindCraft example + VMD scripts use chain A resids `80 81 92`; the scaffold pipeline uses
  chain C resids `651–670`. Confirm which numbering an artifact uses before selecting residues.

## Where things live
- `manuscript/` — living LaTeX log (`main.tex` + `sections/` + `figures/` + `figures/FIGURES.md`
  + `refs.bib`). Built PDF `main.pdf` is committed so the current state is viewable without compiling.
- `bindcraft_8vdl_example/` — worked BindCraft run on 8VDL: design PDBs, `bindcraft-example-twovw.csv`
  (design metrics), VMD viz scripts (`view_*.tcl`) and the rendered `minibinders.gif`.
- `pfemp1/` — the PfEMP1 arm: `data/8VDL.pdb` (crystal structure), `run_pfemp1_scaffold.zip`
  (self-contained RFD3→ProteinMPNN→AF3 scaffold pipeline for the epitope), project rationale
  (`helios_project_rough_3_12.pdf`, `PfEMP1projectOutline.docx`).
- Reference notes (outside this repo): `../_literature/my_memos/minibinder/` — the Helios project
  overview and the `epibind-experiments` project reference.

## Compute / sync
Stage and analyze here; heavy generation/folding (BindCraft, RFD3, AlphaFold3) runs on **Gemini**
(Slurm). Big outputs (PDB/CIF/parquet/trajectories) live on `/tgen_labs`, gitignored — never in
git. Confirm the cluster env and queue before the first run and pin versions in the run log.

## Build the log
`cd manuscript && tectonic main.tex`   # -> main.pdf  (this env has tectonic, not latexmk/pdflatex)
