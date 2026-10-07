# PfEMP1 minibinder analysis — CIDRa1.4 binders from DP4 (v2)

How `counts_annotated.csv` becomes **613 CIDRa1.4 binders**, plus the 18
cross-variant designs and the 38 shortlisted for synthesis.

**This supersedes the earlier package.** It is not a refinement of it — the
comparator changed, and with it the central result. See *What changed from v1*
at the end.

Everything needed to reproduce the result is here, including the input table.
Run from this directory, in order:

```bash
Rscript code/01_fisher_all.R        # ~5 min   baseline + Fisher, all six variants
Rscript code/02_call_binders.R      # ~1 min   the 613, boundaries, mirror test
Rscript code/03_breadth_callouts.R  # ~1 min   breadth, the 38, shortlist
Rscript code/04_other_boundaries.R  # ~1 min   per-variant boundaries
Rscript code/05_figure_array.R      # ~1 min   the six-panel figure
```

Base R only. Scripts 02–05 depend on 01 having run.

## The comparator — the thing that changed

The assay is protein-G beads. The **no-protein wells still carry protein G**;
the CIDR wells carry protein G loaded with **Fc-tagged CIDR**. So a no-protein
control accounts for the beads but not for the Fc, and a design that binds Fc
or the Fc–protein-G complex looks like a CIDR binder against it.

The mAb pools are the matched control. They are also Fc-loaded protein G and
differ from the CIDR samples only in the binding domain, so scoring CIDR
against them subtracts exactly the confound a no-protein well leaves in.

**This is not a hypothetical correction.** Scored against no-protein, several
of the strongest apparent binders are up 38–48× with irrelevant antibodies —
they are Fc binders. The whole "broad across CIDRs" category from v1 was
largely that class, and none of its seven members survives here.

### Building the baseline

All mAb pool and 8pww channels, every concentration (61 in total), each scaled
to 3M reads, then the **per-design median** so each channel counts equally.
Channels are QC'd first and dropped if more than 10% of designs read zero
(damaged) or Spearman < 0.70 against the per-design consensus (atypical).
**50 of 61 survive** — the failed `Pool1_1X`, five high-dropout `_JA`
channels, four of seven `Pool6` channels and `Pool1_3X`. `Pool6` is the
interesting exclusion: low dropout but consistently atypical, and the
stickiest pool for most designs. Per-channel numbers are in
`results/baseline_channel_qc.csv`.

## Calling the 613

**Two thresholds, not one.** Fisher p alone is a poor filter against this
comparator: at high abundance it clears designs at barely 1.1-fold, so the
called set fills with marginal cases. The pair is chosen by a 2-D decoy
search — scan (p, log2FC), keep the pair retaining the most designs at decoy
FDR ≤ 0.02. The non-pfemp1 library members are the decoys: same tube, same
run, no reason to bind a CIDR domain.

> **p ≤ 2.12e-05 and log2FC ≥ 1.9 (3.7-fold) → 613 designs, 8 decoys, FDR 0.020**

The frontier is in `results/fdr_frontier.csv`; looser or tighter points are
available (log2FC ≥ 2.2 gives 475 designs at FDR 0.016).

**The decision boundary is exact.** Fisher p depends only on a member's two
counts and the two fixed sequencing totals, so the called region has a real
edge, not a fitted one. Both conditions must hold, so the boundary is the
envelope of a p curve and a straight fold-change line, meeting at a control
count of ~11 reads: below that the p curve governs, above it the FC line.
At zero baseline the cut needs 16 reads — the detection floor.
See `results/boundary_up.csv`.

## Validation

**The mirror.** The same test in the depletion direction, same p and
|log2FC|: **42 designs, 34 decoys, decoy FDR 1.24**. Decoys are depleted at a
*higher* rate than designs. There is no signal in the opposite tail, which is
what you want to see if the upward calls are real rather than an artifact of
the machinery. `results/calling_summary.csv`.

**Only CIDRa1.4 carries signal.** Run the same 2-D search per variant and
CIDRa1.1, 1.6b and 1.7 reach no cut at FDR 0.05 or even 0.10 at any point in
the grid; CIDRa1.5a and 1.8a only at near-zero yield (6 and 5 designs). Split
the decoys in half, choose the cut on one half and score on the other, and
CIDRa1.4 returns 0.068 against a 0.05 target while the others return 0.26 to
2.04 — a held-out FDR above 1.0 means the cut admits more expected false
designs than real ones.

**In-silico agreement.** `lx_ipae`, which the test never sees, is strongly
shifted in the called set — median 0.607 → 0.463, Wilcoxon p < 2.2e-16 against
an abundance-matched control. The enrichment is concentrated, not graded:
4.4× in the best decile, 1.9× in the second, depleted in deciles 3–10.

## Cross-variant breadth

**Breadth = called in CIDRa1.4 AND positive in ≥3 of the other five** at
p ≤ 1e-03, log2FC ≥ 1.6 (3-fold) → **18 designs** (`results/breadth_designs.csv`).

Two decisions worth stating.

*Why the corroboration thresholds are not CIDRa1.4's.* Applied to the other
five, the CIDRa1.4 pair carries a decoy FDR of **0.33–0.81** — each of those
legs is individually weak, and it is the conjunction that supplies the
stringency, not any one leg. Round values are used instead.

*Why the decoys do not calibrate this.* Only 8 decoys survive the CIDRa1.4
cut, so any subset of the 613 carries ~0–1 of them and the FDR estimate is
counting noise. **The depletion direction is used instead**: among the 613, at
the same p and |log2FC|, 18 are up in ≥3 of five and **0 are down in ≥3**.
Zero down-calls appear anywhere in the threshold grid at k ≥ 3
(`results/breadth_grid.csv`). A reachability column records the fraction of
the 613 for which a down-call is attainable at all (0.91 here) — with counts
bounded below by zero, the depletion tail is slightly handicapped, so the null
is conservative rather than exact.

Cross-reactivity is real but weak: against abundance-matched random sets the
613 sit 1.2–1.4× higher in the other five (p = 0.0005 each), against 4.7× for
CIDRa1.4 itself.

## The shortlist

`results/shortlist.csv` and `results/toOrder.csv` — 38 designs in three
groups, disjoint by priority (breadth > CIDRa1.4 > CIDRa1.1), so a top-10 list
is topped up from further down when an entry is already claimed.

| status | n | ranked by |
|---|---|---|
| `breadth_CIDRa1.4+>=3of5` | 18 | 2nd highest FC of the six |
| `topFC_CIDRa1.4` | 10 | CIDRa1.4 fold change |
| `topFC_CIDRa1.1` | 10 | CIDRa1.1 fold change |

Breadth ranks on the *second* highest fold change so that one strong variant
cannot carry a design. `DP4_14464` leads it at 10.5× and is the standout of
the whole set: called in 5 of 6 variants, elevated in all six, ipae 0.379 (top
~5%), and median mAb fold change only 2.2 — clean where the v1 broad binders
were not. It would have ranked 2nd in the CIDRa1.1 top-10 had breadth not
claimed it first.

## Caveats

- **One sample per variant.** Nothing here separates a CIDRa1.4 protein effect
  from something specific to that sample's preparation. The 613 are a
  candidate list, not confirmed binders.
- **The 0.02 FDR is optimistic.** The cut is chosen *and* scored on the same
  14,241 decoys: the search scans 4,590 (p, log2FC) cells and keeps the one
  retaining the most designs subject to FDR ≤ 0.02, so it lands preferentially
  where the decoy count happened to fall low. Over 40 random decoy splits —
  choose the cut on one half, score it on the held-out half — the median
  held-out FDR is **0.026** (IQR 0.018–0.036, range 0.007–0.056), which
  corresponds to ~10 decoys at 613 designs against the 8 observed.
  `code/06_selection_bias.R`, `results/selection_bias.csv`.
- **Zero down-calls bounds the breadth FDR, it does not measure it.** A
  Poisson upper limit on zero gives FDR < 0.18 at 18 designs.
- **Decoys are not perfect negatives.** They are real designs against other
  targets and could carry their own CIDR-independent behaviour.
- **Small counts.** Several call-outs rest on baseline counts under 10, so
  their fold changes are wide even where the p-values are convincing.

## What changed from v1

| | v1 | v2 |
|---|---|---|
| comparator | pooled no-protein | 50 QC'd non-CIDR (Fc-loaded) channels |
| cut | p only, decoy q ≤ 0.10 | p **and** log2FC, decoy FDR ≤ 0.02 |
| called | 406 | **613** |
| breadth | 7 by specificity margin | 18 by ≥3-of-5, depletion-calibrated |
| breadth overlap | — | **none of the v1 seven survives** |

The v1 broad category was measuring Fc/protein-G stickiness. Three of its
seven are still CIDRa1.4 binders here (`DP4_15369`, `DP4_23562`, `DP4_18039`);
the other four fall out entirely, and all seven sit in the top 15% of the
library for mAb binding, three of them at the 99th–100th percentile.

## Input data

`data/counts_annotated.csv` — 36,000 × 147. **The repaired version**
(2026-09-23 or later): earlier copies were field-shifted on every minibinder
row because `tsvtoannotatedcounts.R` wrote the table with `quote=FALSE` and
the `lx_hotspots` JSON split on its own commas. `loadCounts()` refuses to
proceed unless the file has 147 columns, no blank header names and numeric
count columns.

## Layout

```
code/     00_common.R  config, baseline QC, Fisher, helpers
          01_fisher_all.R        02_call_binders.R
          03_breadth_callouts.R  04_other_boundaries.R
          05_figure_array.R      06_selection_bias.R
data/     counts_annotated.csv                (32 MB)
results/  CIDRa14_binders_613.csv   the called set, with sequences, metrics
                                    and fold changes in all six variants
          breadth_designs.csv       the 18
          callouts_38.csv / shortlist.csv / toOrder.csv
          boundary_up.csv / boundary_down.csv    exact decision boundaries
          fdr_frontier.csv          yield vs FDR across the 2-D grid
          breadth_grid.csv          up/down tallies across thresholds
          calling_summary.csv       up and down at the chosen cut
          baseline_channel_qc.csv   per-channel dropout, rho, kept
          selection_bias.csv        held-out FDR over 40 decoy splits
          fisher_all.rds            p and log2FC per member per variant
figures/  CIDRarray.pdf             six variants, boundaries, call-outs
```
