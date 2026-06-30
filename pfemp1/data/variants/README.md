# PfEMP1 variant panel — the breadth target set

The AF3 breadth screen folds every LX design against this panel and ranks by how many
variants it binds (ipTM > 0.85). The panel defines what "broad" means for this project, so
it is a primary scientific input — committed (small), not regenerated.

**Canonical file:** `pfemp1/af3_breadth/inputs/variants/panel.fasta` — one record per variant,
each the full antigen sequence, no chain labels (the emitter assigns chain A = variant,
chain B = binder). Target size: **42 CIDR variants** (the set John's last round used).

**Status:** NOT yet in the repo. Needed from John / the upstream `epibind-experiments` data.
Record here, when added: where the 42 sequences came from, which CIDR class/subtype each is,
and whether they are full CIDR domains or epitope-bearing fragments.

Until then, `panel.example.fasta` (the single 8VDL chain-C fragment) stands in for local
smoke-testing only.
