# Clustering the minibinder designs — a characterization

*A walkthrough for Olivia. Goal: understand what "structural" and "sequence" clustering actually
measure on our designs, and what they tell us. This is characterization only — we are **not** picking
a set to synthesize yet.*

---

## Why we cluster at all

Latent-X generated a lot of candidate minibinders, and AlphaFold3 folded each one against the
42-variant PfEMP1 panel. Generating designs is cheap; **making them in the lab is expensive.** So
before we synthesize anything, we want to know: *how much of this set is redundant?* If two designs
are basically the same molecule, we only need to make one. Clustering groups "similar" designs so we
can see how many genuinely-distinct ones we have.

The catch is that "similar" can mean two different things, and they don't have to agree:

- **Structural similarity** — do two designs fold into the same 3D shape?
- **Sequence similarity** — are two designs built from nearly the same amino-acid string?

We measured both, three ways total, and ran four standard clustering algorithms on each. This doc
explains what each one saw.

---

## What got clustered

- **5,291** designs had a finished AF3 fold at the on-target antigen (HB3VAR03 CIDRα1.4, the 8VDL
  target). The designs themselves have no standalone structure files — Latent-X only sent us
  sequences — so we take the **minibinder chain out of the AF3 complex** as its structure.
- We drop **95** designs whose model was low-confidence (mean pLDDT < 70; a bad model isn't a
  trustworthy structure to compare). That leaves **5,196** designs, all 103 amino acids long.
- Every design is compared to every other design (~14 million pairs), three ways:
  | View | Tool | Distance = |
  |------|------|-----------|
  | **Structure (TM-score)** | US-align | `1 − TM` (0 = identical fold, ~1 = unrelated) |
  | **Structure (RMSD)** | US-align | backbone RMSD in Ångströms |
  | **Sequence** | MMseqs2 | `1 − identity` (0 = same sequence, 1 = no shared identity) |

---

## How each similarity is computed

All three reduce a pair of designs to one number; we then cluster on **distance** (0 = identical).
A useful fact throughout: **every design is exactly 103 residues long**, which simplifies the
structural comparisons (below).

### Structure — RMSD (root-mean-square deviation)

First superimpose the two structures to minimize the average squared distance between corresponding
atoms — the optimal rotation $R$ and translation $t$ come from the **Kabsch algorithm** — then:

$$\mathrm{RMSD} = \sqrt{\frac{1}{N}\sum_{i=1}^{N} \left\lVert \mathbf{r}^{A}_{i} - (R\,\mathbf{r}^{B}_{i} + t) \right\rVert^{2}}$$

where $N$ is the number of compared atoms (the aligned residues of the two 103-mers) and
$\mathbf{r}^{A}_i,\mathbf{r}^{B}_i$ are their coordinates. Units are **Ångströms**; 0 = perfect
overlay, and we use `distance = RMSD` directly.

Because it averages *squared* deviations, RMSD is dominated by the worst-fitting residues — a single
floppy terminus can inflate it even if the core matches perfectly. But since all our designs are the
**same length**, RMSD values are directly comparable across every pair (no size confound), which makes
it a clean, physically-interpretable structural metric here.

### Structure — TM-score (template-modeling score)

Same superposition, but instead of averaging squared distances it sums a per-residue score that
*saturates* — so far-apart residues stop mattering:

$$\mathrm{TM} = \max\left[\;\frac{1}{L}\sum_{i=1}^{L_{\mathrm{aln}}} \frac{1}{1 + (d_i/d_0)^2}\;\right]$$

- $L$ = length of the reference chain (here 103); $L_{\mathrm{aln}}$ = number of aligned residue pairs
- $d_i$ = distance between the $i$-th aligned pair after superposition
- $d_0 = 1.24\,\sqrt[3]{\,L-15\,} - 1.8$ — a length-dependent length scale ($\approx 3.7$ Å for $L=103$)
- the $\max$ is taken over superpositions/alignments

Each residue contributes between 1 (perfectly overlaid) and $\to 0$ (far apart), so
$\mathrm{TM}\in[0,1]$ and — unlike RMSD — a few outlier residues can't wreck it; it reports how well
the **core fold** agrees. The $1/L$ normalization makes it length-independent (its usual advantage
over RMSD — though with our constant 103-mers that advantage isn't doing much work). Rule of thumb:
$\mathrm{TM} > 0.5$ ≈ same fold, $\mathrm{TM} \approx 0.17$ ≈ two random structures. We use
`distance = 1 − TM`.

*(Both RMSD and TM come out of the same **US-align** superposition; it reports TM normalized by each
chain's length and we take the larger of the two.)*

### Sequence — MMseqs2 percent identity

No structure at all — just the amino-acid strings. **MMseqs2** aligns two sequences (a fast k-mer
prefilter, then a gapped Smith–Waterman alignment) and reports **percent identity**:

$$\mathrm{identity} = \frac{\text{number of identical aligned residues}}{\text{alignment length}}$$

e.g. two 103-mers differing at 10 positions → $93/103 \approx 0.90$. Because our designs are all
full-length 103-mers, the alignment usually spans the whole sequence. We use
`distance = 1 − identity` (0 = same sequence, 1 = nothing in common).

Note that two designs can be nearly identical in **sequence** yet differ slightly in **fold**, or
share a fold with quite different sequences — which is exactly why the sequence and structure views
disagree (Figure 5).

---

## The four clustering algorithms (in one line each)

All four read the same distance table; they just decide "who groups with whom" differently. Running
several and comparing is a robustness check — if they agree, the grouping is real.

- **DBSCAN** — density: designs packed close together form a cluster; loners stay alone.
- **Agglomerative** — repeatedly merge the two closest groups until nothing is closer than the cutoff.
- **GROMOS** — pick the design with the most near-neighbors, call it + its neighbors a cluster, remove, repeat.
- **k-medoids** — pick representative designs and assign everyone to the nearest one.

Each cluster keeps a **medoid** — the single most central *real* design — as its representative.

---

## What we found

### 1. How close is each design to its nearest neighbor?

![nearest-neighbour histograms](figures/nn_histograms.png)

For every design, we take the distance to its single most-similar neighbor and histogram it. This is
the core "how redundant is the set?" picture.

- **Sequence (right panel):** there's a small spike right at 0 — those are **~198 designs that are
  near-identical (>98%) to another design** (true duplicates). But then a gap, and the bulk of designs
  sit around 80% identity to their closest neighbor. So most designs are *similar but distinct*, not copies.
- **Structure–TM (left):** a broad hump centered at TM ≈ 0.80. Most designs' closest structural
  neighbor is "same general fold, not the same structure."
- **Structure–RMSD (middle):** the red dashed line (0.5 Å) sits in the near-duplicate left tail — only
  ~5% of designs have a backbone that close to another. (We originally set this cutoff to 2 Å, which
  was far too loose and merged almost everything; 0.5 Å is the "near-identical backbone" threshold.)

**Takeaway:** true duplication is *low*. Latent-X gave us a genuinely varied set, not a pile of copies.

### 2. Redundancy is a choice, not a fixed number

![threshold sweep](figures/threshold_sweep.png)

How many distinct designs you "have" depends entirely on where you draw the similarity line. This plot
sweeps the cutoff and shows the % of designs that survive as distinct. The dashed lines are our current
defaults (TM 0.10, RMSD 0.5 Å, sequence 0.10). The lesson: each metric has its own sensible range, and
the redundancy count you report is a **choice of threshold**, not a fixed fact — e.g. an RMSD cut of
0.5 Å ("near-identical backbone") flags far fewer designs than 2 Å would ("vaguely similar"). *(This
sweep uses single-linkage, which merges more aggressively than the four algorithms in the table, so the
exact %s differ — the shape is the point.)*

### 3. Cluster sizes: mostly singletons

![cluster sizes](figures/cluster_sizes.png)

At the default cutoffs, most "clusters" are a single design — **all three views are singleton-dominated**
(TM 4,091 singletons, RMSD ~4,950, sequence 4,894). Structure-TM (TM ≥ 0.90 = "same fold") has the
longest tail, up to 107 designs; RMSD at 0.5 Å ("near-identical backbone") and sequence both top out
around 5–25. **A sea of singletons + a few small groups = a diverse library with a little redundancy.**

### 4. A map of the design space

| Fold — TM ≥ 0.90 | Backbone — RMSD ≤ 0.5 Å | Sequence — identity |
|:--:|:--:|:--:|
| ![tm map](figures/embedding_tm.png) | ![rmsd map](figures/embedding_rmsd.png) | ![seq map](figures/embedding_sequence.png) |

Each dot is one design, placed so that similar designs are near each other (classical MDS — think of it
as flattening the 14-million-pairs distance table down to a 2-D picture). Gray = singleton/other; colors
= the largest clusters. The story is the same across all three views: a **big diffuse cloud** (thousands
of distinct designs spread across the space) with a **few tight knots** (the redundant groups). The set
is broad. Note the knots shrink as the criterion gets stricter — the TM "same-fold" map has the biggest
groups (largest 107), while the RMSD "near-identical-backbone" (0.5 Å) and sequence maps have only small
tight clusters (largest ~22 and ~5). Same set, three lenses.

#### Where the map comes from (and what the axes mean)

**First, the distance matrix.** Everything — both the clustering and these maps — runs off one big
table. Using the formulas in ["How each similarity is computed"](#how-each-similarity-is-computed) we
compare **every design against every other design** and write each distance into a grid: design *i*
down the side, design *j* across the top, and cell (*i, j*) = how different they are (0 on the diagonal,
since a design is identical to itself; and the grid is symmetric, *i*-to-*j* = *j*-to-*i*). For a toy
set of 4 designs it might look like:

```
          A     B     C     D
   A    0.00  0.05  0.42  0.40
   B    0.05  0.00  0.44  0.39
   C    0.42  0.44  0.00  0.11
   D    0.40  0.39  0.11  0.00
```

Here A and B are near-duplicates (0.05 apart), C and D are another close pair, and the two pairs sit
far from each other. Do this for all 5,196 designs and you get a 5,196 × 5,196 table (~14 million
numbers). That table *is* the input to everything else.

**Reading the map: it's like rebuilding a map from a mileage chart.** Picture being handed a table of
driving distances between US cities but no actual map. You could still lay the cities out on paper so
the gaps match the mileages — Boston next to New York, both far from LA. That's exactly what the
design-space plots do with our distance table: find a 2-D arrangement where **near = similar**. The
method is **classical MDS** (also called **Principal Coordinates Analysis, PCoA**).

It is **not PCA**, even though people often assume so. PCA needs a list of measured *features* for each
item (length, charge, …) and finds the directions of biggest spread in those features. We have no
feature list — only the pairwise distances — so PCA doesn't apply; MDS is the tool that works straight
from a distance table. (Fun fact: on ordinary straight-line distances the two give the identical
picture, so you can think of MDS as "PCA rebuilt from a distance chart.")

Under the hood it's a single **diagonalization** — the standard operation that pulls out a table's few
"natural directions." For the US-mileage chart those directions come out as roughly **east–west** and
**north–south**: the two axes that explain most of the spread. Each direction also gets a number (its
*eigenvalue*) telling you how much of the spread it accounts for. Our plot axes ("MDS axis 1 / 2") are
just the two biggest such directions of the design distance table — they have no built-in physical
meaning like "number of helices."

For the curious, the actual recipe: square the distances, re-express them relative to the group's
center (*double-centering*), then diagonalize that matrix `B`:

$$B = -\tfrac{1}{2}\,J\,D^{2}\,J, \qquad J = I - \tfrac{1}{n}\mathbf{1}\mathbf{1}^{\top}, \qquad B = V\,\Lambda\,V^{\top}$$

$D$ is the distance table, $D^2$ is it squared entry-by-entry, and the "coordinates" are the top
eigenvectors $V$ scaled by the square roots of their eigenvalues $\Lambda$.

*Worked example — 3 designs whose distances happen to form a 3-4-5 right triangle:*

```
D =           D^2 =          B = -1/2 · J · D^2 · J =
[0 4 3]       [ 0 16  9]     [ 2.778  -2.556  -0.222]
[4 0 5]       [16  0 25]     [-2.556   8.111  -5.556]
[3 5 0]       [ 9 25  0]     [-0.222  -5.556   5.778]

diagonalize B  ->  eigenvalues = [12.96,  3.70,  0.00]   (how much each axis explains)
                   coords (axis1, axis2):
                     design 1: ( 0.66,  1.53)
                     design 2: (-2.81, -0.46)
                     design 3: ( 2.15, -1.07)
```

Measure the distances between those three recovered points and you get back **exactly** 4, 3, and 5 —
the layout was rebuilt from the distances alone. Notice the third eigenvalue is **0**: three points
only ever need 2-D to draw, so here the top-2 axes carry **100%** of the structure and the map is
perfect.

**Our real data is nowhere near that, and the eigenvalues say so.** For the 5,196 designs, the
**top-2 axes carry only ~24% of the distance structure** — about three-quarters of it lives in
dimensions the picture cannot show. Two consequences, and they matter:

1. **Read the maps qualitatively.** Only **proximity** means anything (near = similar); the axis
   **sign and orientation are arbitrary** (don't compare the TM and sequence maps axis-to-axis); the
   axes carry no physical units.
2. **Never cluster on the map coordinates** — cluster on the distance table itself (which is what we
   do). Clustering the 2-D coordinates would discard ~76% of the information and fuse designs that are
   genuinely far apart. You can see this failure directly in §7: distinct clusters, whose members are
   all within 0.5 Å in *true* RMSD, have **overlapping boxes** on the map. The projection merges what
   the real metric separates. (The rule of thumb: embedding-then-clustering is only defensible when
   the retained axes *dominate* the eigenvalue spectrum — 100% in the triangle example, 24% here.)

### 5. Do structure and sequence agree on what's redundant?

![ARI heatmap](figures/ari_heatmap.png)

This grid scores how much each pair of methods agrees (adjusted Rand index; bright = agree, dark =
don't). Three bright blocks on the diagonal — the four methods *within* each view (TM, RMSD, sequence)
agree with each other — plus some **TM↔RMSD** agreement (both are structural). But the
**structure↔sequence off-diagonal blocks are black** — agreement ≈ 0. Structure and sequence flag
*different designs* as redundant, and this holds even with the RMSD cutoff corrected (it isn't an
artifact). That makes sense: two designs can share a fold with different sequences, or share a
sequence and fold slightly differently — the two views catch different things. **This is why we look
at both.**

### 6. What the cluster centers actually look like

![cluster centers](figures/cluster_centers.png)

The six largest structural clusters (TM view), each shown as its central design. They're all **α-helical
bundles** (common for de novo minibinders), but with clearly **different topologies** — 3-helix vs
4-helix, different packing. So the structural clusters aren't an artifact; they're real, distinct folds.

### 7. From the map to the structures — the three views compared

Same treatment for each view: box the five biggest clusters on its map (**C1–C5**), then render those
exact cluster centers. Each view also gets an **OUT** — the design with the largest *mean distance to
all five centers*, **measured in that view's own metric on the real distance matrix**, not by eyeballing
the map (with only ~24% of the structure visible, "looks far away" proves nothing).

Read the maps as: panel **A** = whole space with OUT starred; panel **B** = zoom on the clusters. In all
three, boxes overlap in panel B — that's the projection squashing distinct groups together, *not* the
clusters merging.

#### Structure — TM (same fold, TM ≥ 0.90)

| | |
|:--:|:--:|
| ![tm map](figures/map_structural_tm.png) | ![tm centers](figures/centers_structural_tm.png) |

#### Structure — RMSD (near-identical backbone, ≤ 0.5 Å)

| | |
|:--:|:--:|
| ![rmsd map](figures/map_structural_rmsd.png) | ![rmsd centers](figures/centers_structural_rmsd.png) |

#### Sequence — MMseqs identity (≥ 90%)

| | |
|:--:|:--:|
| ![seq map](figures/map_sequence.png) | ![seq centers](figures/centers_sequence.png) |

**What the comparison shows** (VMD colours secondary structure: purple = helix, yellow = β-strand,
cyan = turn):

- **Both structural views put a β-sheet design at the extreme.** TM's outlier is a near-pure β-barrel;
  RMSD's is a β-sheet (5.1 Å from every center). That's a sanity check that these metrics do what they
  claim: the most structurally-distant thing from a pile of helical bundles is a β fold.
- **The sequence view's outlier is an ordinary α-helical bundle.** It is the design sharing the least
  sequence with anything — and it's structurally unremarkable. **Being sequence-unique tells you nothing
  about being structurally unusual.** This is the ARI ≈ 0 result from §5 made visible: the two views
  really are measuring different things.
- **The sequence cluster centers don't share an architecture** — C1–C4 are helical bundles of *different*
  topologies and **C5 is mixed α/β**. Sequence clustering groups by string, and the folds come out mixed.
  The structural cluster centers, by contrast, are all variations on one helical theme — as they must be,
  since that's what those metrics select on.
- **The knots are helical; the cloud is not.** Every view's redundant groups are helical bundles, yet the
  designs out in the empty space include β and α/β folds. "The design space is broad" isn't just a number —
  it's different fold classes.

`labels_<view>.csv` (next to this doc) maps each label to its `binder_id` if you want to pull the
structures yourself.

---

## Bottom line

- The design set is **diverse**, not redundant. Redundancy depends on which measure you use:
  ~**3%** are near-identical in *sequence* (≥90% identity), ~**3%** are near-identical in *backbone*
  (RMSD ≤ 0.5 Å), and ~**16%** share a close *fold* at the looser "same-fold" bar (TM ≥ 0.90). Most
  designs are one of a kind.
- Requiring **agreement across all three views** (the consensus), only **167 of 5,196 designs
  (3.2%)** are redundant — i.e. **5,029 are distinct** by any reasonable measure. That's the
  hard-core, defensible redundancy number.
- **Structure and sequence measure different redundancy** (they agree ~0%, even with RMSD corrected).
  Whatever we eventually do, we should decide *which* notion of "the same binder" we care about — they
  are not interchangeable.
- All designs are exactly **103 aa**, so RMSD is directly comparable across every pair (TM's
  length-normalization isn't doing much work here); at the near-duplicate cutoff (0.5 Å) it agrees with
  sequence that ~3% are near-identical.
- The **redundant groups** are α-helical bundles with several distinct topologies — but the design set
  as a whole is **not** all-helical: a design pulled from the empty part of the RMSD map turns out to be
  a **β-sheet** fold (§7). The knots are helical; the broad cloud spans more than that.

## What we are *not* doing yet

We have **not** picked a "non-redundant set to synthesize." That needs a decision about which
similarity to dedup on and how strict to be — a separate conversation, informed by this picture.

---

## Where the data lives (if you want to dig in)

Everything is on **Gemini**, under the lab-space clone (nothing here lives in git — it's too big):

```
/tgen_labs/altin/alphafold3/workspace/CF-Genesis-Helios-Project/pfemp1/af3_breadth/
├── inputs/
│   ├── binders.csv                 # binder_id, sequence  (the 21,759 Latent-X designs)  [also in git]
│   └── variants/panel.fasta        # the 42 CIDR variants                                 [also in git]
├── 05_af3/
│   ├── outputs/                    # THE BIG ONE: 222,013 AF3 complex folds, one dir per <binder>__<variant>
│   └── inputs_manifest.csv         # maps each fold dir -> binder_id, variant_id
└── 07_cluster/                     # <-- the clustering (this doc's data)
    ├── pdbs/                        # one extracted minibinder structure per design (5,291 PDBs)
    ├── extracted_index.csv          # binder_id -> which fold it came from + mean pLDDT
    ├── dist_ids.txt                 # the row/column order for every matrix below  (5,196 ids)
    ├── dist_structural_tm.npy        # 5196 x 5196 distance matrices (numpy; distance = 1 - TM)
    ├── dist_structural_rmsd.npy      #   (RMSD, Angstrom)
    ├── dist_sequence.npy             #   (1 - identity)
    ├── dist_*_nn.csv / dist_*_hist.txt   # nearest-neighbour tables + the histograms in this doc
    ├── dist_sequence.m8              # raw MMseqs hits (re-parse without re-running)
    ├── clustering_<view>/<method>/  # membership.csv, centers.csv, centers/*.pdb  (view x method)
    ├── consensus_*.csv              # cross-method agreement, consensus membership, representatives
    └── characterization/            # the figures + stats.json in this doc
```

**Rule of thumb: big data stays on Gemini, small tables travel.** Don't bulk-download
`05_af3/outputs/` (hundreds of GB, hundreds of thousands of folders). The clustering tables in
`07_cluster/` are small and fine to pull; the distance matrices are ~110 MB each. See
`pfemp1/af3_breadth/HANDLING_OUTPUTS.md` for the transfer workflow (use `gemini-data1` for
laptop↔cluster copies).

**To load and play with it in Python** (on Gemini, or after pulling the small files):

```python
import numpy as np, pandas as pd
ids = open("07_cluster/dist_ids.txt").read().split()          # order of rows/cols
D   = np.load("07_cluster/dist_structural_tm.npy")            # 5196 x 5196, distance = 1 - TM
memb = pd.read_csv("07_cluster/clustering_structural_tm/gromos/membership.csv")   # who's in which cluster
idx  = pd.read_csv("07_cluster/extracted_index.csv")          # provenance + pLDDT per design
# e.g. the 10 designs most similar to design 0:
order = D[0].argsort()[1:11]
print([ids[i] for i in order])
```

The scripts that produced all of this are in `pfemp1/af3_breadth/scripts/`
(`extract_binder_chains.py`, `build_distance_matrix.py`, `cluster_redundancy.py`,
`compare_clusterings.py`, `characterize_clustering.py`) — each takes `--help`. Run them in the
`helios` conda env (`conda env create -f environment.yml` at the repo root).

## Reproduce this

Everything here is regenerable (see `pfemp1/af3_breadth/`):

```bash
# 1. cluster (on Gemini; US-align + MMseqs, four methods each; ~overnight for US-align)
sbatch hpc/cluster_structures.sbatch /scratch/.../05_af3/outputs
# 2. characterization figures + stats
python3 scripts/characterize_clustering.py --cluster_dir 07_cluster --out_dir 07_cluster/characterization
# 3. cluster-center structure renders (local, VMD): the 1x6 montage in figure 6
```

`stats.json` (next to this file) holds the exact numbers each figure quotes.
