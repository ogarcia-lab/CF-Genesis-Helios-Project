# Project presentation — slide-by-slide outline

A scaffold for the intro/overview talk on the minibinder project. Built as a teaching tool as
much as a presentation: several of these slides are things we both learn by making them, so
treat the "you build" notes as research tasks, not just formatting.

**The narrative is a funnel:** the lab → why malaria matters → where current tools fall short
(the gap) → the one biology insight that lets us attack it → our approach → how the design tools
work → our specific methods → what we have so far → where you fit and what's next.

**How to use this doc.** Each slide below has: a one-line *purpose* (the single thing the slide
must land), *content* (bullets that go on it), a *visual* suggestion, and *you build / verify*
(what to research or make). Keep one idea per slide. Pull a citation for every scientific claim —
don't assert biology without a source; that's good practice and it's half the point of the
exercise. Anything you're unsure of, mark `[verify]` and we'll check it together.

---

## 1. Title

- **Purpose:** name the project and who's doing it.
- **Content:** project title (e.g. *"Broadly-acting minibinders against conserved PfEMP1
  epitopes"*), your name, Altin Lab / TGen, date. One-line subtitle stating the hypothesis in
  plain language.
- **Visual:** a single clean image — a minibinder docked on the target (we can pull a frame from
  `bindcraft_8vdl_example/minibinders.gif`).

## 2. The lab

- **Purpose:** orient the audience on where this work lives before diving into the science.
- **Content:** John Altin's lab at TGen — what kind of work it does, and the key point that it
  **mixes wet-lab experiments with computation** (design in silico, then validate at the bench).
  The class of problems: antigens, antibodies/binders, high-throughput serology. The main
  methods, briefly (design tools + high-throughput assays like PepSeq). Keep it to a few bullets.
- **Visual:** a simple "compute ⇄ experiment" loop diagram.
- **You build / verify:** ask John (or check the lab site) for the one-sentence description of the
  lab's mission he'd want on this slide.

## 3. Why malaria?

- **Purpose:** establish the stakes — why this disease is worth a hard project.
- **Content:** burden (cases/deaths per year, who it hits hardest); that *severe* malaria — not
  just infection — is what kills, and it's driven by infected red blood cells sticking to blood
  vessel walls (cytoadhesion). This sets up the mechanism we target later.
- **Visual:** one strong statistic, large, plus a map or the *P. falciparum* life-cycle cartoon.
- **You build / verify:** get current WHO numbers and cite them (`[verify]` until you have the
  source in hand — don't use a number you can't point to).

## 4. Current treatments — and where they fall short (the gap)

- **Purpose:** show that despite real tools, a specific gap remains — the opening for our work.
- **Content:** what exists and *why it works*: bednets/vector control; artemisinin combination
  therapies (drugs); the RTS,S and R21 **vaccines**; anti-sporozoite **monoclonal antibodies**.
  Then *where they fall short*: drug **resistance** is spreading; vaccines/immunity largely target
  the parasite's **variable** surfaces, so protection is strain-limited and wanes; and **nothing
  in the clinic targets the cytoadhesion step** that actually causes severe disease.
- **Visual:** a two-column "works / falls short" table, or a timeline of interventions with the
  gap circled.
- **You build / verify:** one citation per tool you name (a vaccine efficacy number, a resistance
  report). This is the most citation-heavy slide — that's fine, it's how the gap gets credible.

## 5. The scientific crux — PfEMP1 and its *conserved* hotspots

- **Purpose:** deliver the "aha." This is the single insight the whole project rests on. If the
  audience remembers one slide, make it this one.
- **Content, in order:**
  1. **PfEMP1** is a protein the parasite puts on the infected-RBC surface. It grabs host
     receptors on blood-vessel walls (EPCR, CD36, ICAM-1) — *that* gluing-on is cytoadhesion,
     the cause of severe malaria.
  2. The parasite dodges the immune system by **antigenic variation** — it constantly changes
     PfEMP1's sequence. This is *why* vaccines and natural immunity are strain-specific and keep
     failing.
  3. **The catch:** the exact residues PfEMP1 uses to grip its host receptor **can't change** —
     they're functionally conserved (if they mutated, the parasite couldn't stick). That's the
     crack in the armor.
  4. **So:** a binder aimed at those conserved contact residues can recognize **many variants at
     once — broad, not variant-specific.** That's our whole strategy in one sentence.
- **Visual:** cartoon of PfEMP1 on an iRBC binding an endothelial receptor, with the conserved
  contact patch highlighted; a small inset showing "variable everywhere else, conserved here."
- **You build / verify:** this comes from **Reyes et al., *Nature* 636:182–189 (2024)**
  (doi:10.1038/s41586-024-08220-3) — the paper that found broadly inhibitory antibodies against
  these conserved sites and gave us our target. Read the abstract + figure 1; cite it here.

## 6. Our goal & approach

- **Purpose:** state plainly what we're trying to do and how, now that the gap and the insight
  are on the table.
- **Content:** **Goal** — design small proteins ("minibinders") that hit PfEMP1's conserved
  hotspots and therefore bind broadly across variants (a step toward blocking cytoadhesion).
  **Approach, two halves:** (1) **generative AI** to design candidate binders, (2) **experimental
  methods** to validate which ones actually work. Name our specific structural target: **8VDL**
  (a PfEMP1 CIDRα1.4 domain + the C7 antibody from the Reyes paper), conserved EPCR-binding
  epitope, hotspots **F655 / F656 / E666**.
- **Visual:** goal in one line up top; a two-box "design ↔ validate" split below.

## 7. How the tools work — I: the algorithms *(one of two)*

- **Purpose:** demystify *how a computer invents a protein*, conceptually — no heavy math.
- **Content:** the idea in three moves: (1) a generative model proposes a **backbone shape**
  positioned against the target (diffusion / hallucination); (2) an **inverse-folding** model
  assigns an amino-acid **sequence** that would fold into that shape; (3) a **separate** model
  (AlphaFold3) predicts whether that sequence actually folds and binds — a reality check the
  generator doesn't get to grade itself on. Keep it conceptual; resist the urge to put loss
  functions on the slide.
- **Visual:** a 3-panel strip: shape → sequence → predicted structure/score.
- **You build / verify:** this is a genuine learning slide for both of us — read a short intro on
  diffusion models for proteins and on ProteinMPNN; we'll compare notes.

## 8. How the tools work — II: how we use them in the lab *(two of two)*

- **Purpose:** turn the algorithms into *our workflow* — the more important of the two for
  understanding the project.
- **Content:** the pipeline as a diagram: **design** (generate thousands of candidates) →
  **in-silico filter** (fold-check + breadth score — slide 10) → **synthesize** the survivors →
  **assay** them (slide 11) → **hits**. Emphasize the funnel: many designs in, few worth making.
- **Visual:** one horizontal pipeline arrow with the counts shrinking left→right.

## 9. Methods — design generation

- **Purpose:** what actually made our candidate designs.
- **Content:** three design engines we use, one line each on what makes them different:
  **BindCraft** (hallucinate a binder through an AF2 model), **RFdiffusion3 + ProteinMPNN**
  (diffuse a backbone, then inverse-fold it), **Latent-X** (a latent/diffusion generator run
  off-cluster, delivered as a big CSV of designs). Rough counts: our current Latent-X batch is
  ~484,000 generated → **~21,800 pass** the generator's own filters.
- **Visual:** three logos/labels with a one-line descriptor and a design count under each.
- **You build / verify:** the Latent-X counts are in `pfemp1/data/lx/README.md`. If you run more
  BindCraft on Tamarind (see slide 13), add those counts here.

## 10. Methods — in-silico selection (the AlphaFold3 breadth screen)

- **Purpose:** answer "which designs are worth making?" — this is the prediction work we're
  running right now, and it *is* the selection step.
- **Content:** we can't synthesize all ~21,800 passing designs — there's room for **~10,000** on
  the DP4 assay array. So we score **breadth**: fold each design against a panel of **42 CIDR
  variants** with **AlphaFold3** (each pairing = one two-chain prediction: variant + minibinder),
  read the **interface confidence (ipTM)**, and rank designs by **how many of the 42 variants
  they're predicted to bind (ipTM > 0.85)**. Broad binders rise to the top → the top ~10,000 go
  on the array. *Scale, as a "wow" number:* 21,759 × 42 ≈ **914,000 AlphaFold3 folds**, running
  now on the TGen GPU cluster.
- **Visual:** a **binder × variant heatmap** — designs as rows, the 42 variants as columns, each
  cell colored by ipTM (green = predicted bind). A design that's green across the row = broad. An
  arrow: "count the greens → breadth score → rank." *(We'll drop in the real heatmap once the
  screen finishes; use a mock for now.)*
- **You build / verify:** the pipeline lives in `pfemp1/af3_breadth/` (has its own README); the
  0.85 threshold is inherited from last round and we're re-checking it against this round's
  numbers, so mark it `[verify]` on the slide.

## 11. Methods — experimental validation

- **Purpose:** how the computational picks get tested for real.
- **Content:** the selected designs are synthesized and screened in high throughput with
  **PepSeq** on the **DP4** array — the wet-lab readout of which designs actually bind. Note what
  data we already have vs. what's pending.
- **Visual:** a simple assay schematic (design library → PepSeq → binding readout).
- **You build / verify:** ask John for the one-slide version of how PepSeq/DP4 works and what
  data is in hand; cite the lab's PepSeq method.

## 12. Results so far

- **Purpose:** show progress honestly — it's early, and saying so is good science.
- **Content:** what we have from each design method today: a worked **BindCraft** example set on
  8VDL (with structures + interface metrics); the **Latent-X** breadth screen **mid-run**; a
  backlog of designs waiting to be screened. Be explicit about what's **preliminary**.
- **Visual:** the BindCraft `minibinders.gif` frame (design docked on the highlighted hotspot),
  plus a placeholder for the breadth heatmap.
- **You build / verify:** don't over-claim — label everything preliminary until the assay speaks.

## 13. Roadmap & where you fit

- **Purpose:** show the audience (and yourself) where your contribution lands and what's next.
- **Content:** the timeline as an arrow: designs in hand → **breadth screen (running)** →
  DP4 synthesis → **PepSeq assay** → hits → iterate. Mark the piece **you** own. Concrete next
  action: **you can run more BindCraft jobs on Tamarind while we wait for the Latent-X screen** —
  more candidates to compare across methods.
- **Visual:** a roadmap arrow with a "you are here" and a "your task" marker.

---

## Notes for building it

- **One idea per slide.** If a slide has two messages, split it.
- **Cite as you go.** Every biology/number claim gets a source; use `[verify]` as a placeholder
  and we'll resolve them together before you present.
- **Leave the epitope numbering out of the deck.** The target's residues are referenced two ways
  across our files (chain A 81/82/92 vs chain C 655/656/666) — that matters at the bench but will
  only confuse an audience. It stays in the lab notebook.
- **Slides 7 and 8 are the learning core** — building them well is how you'll understand the
  project. Take your time there; ask questions.
