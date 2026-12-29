# Free-Energy and Enhanced-Sampling Simulations (`pfemp1/md/FEP`)

This directory houses two distinct free-energy operations on `HB3VAR03` PfEMP1 and its minibinders. Keeping them separate avoids mixing design optimization with mechanistic characterization of the target protein.

## Nomenclature: Headgroup Conformation vs. Partner Occupancy

Raghavan et al. (*Structure*, 2023) label the compact `8C3Y` cryo-EM conformation as the *"Unbound state"* and the extended `8C44` conformation as the *"Bound" state*. Because our simulations also compare trajectories with and without a minibinder present, we keep headgroup conformation strictly separate from partner occupancy across all documentation and figures.

| Axis | Standard terms | Physical meaning and PDB mapping |
| :--- | :--- | :--- |
| Headgroup conformation | **Open** vs. **Closed** | **Open:** `NTS-DBLalpha1.7` displaced, `EB/EBS` kinked (`CA(F655)-CA(E666) ~ 8.8 A`), `F656` exposed (`8C44` and `8VDL`; *"Bound" state* in Raghavan et al.). **Closed:** `NTS-DBLalpha1.7` packed against `CIDRalpha1.4`, `EB/EBS` straight (`~14.9 A`), `F656` buried (`8C3Y`; *Unbound state* in Raghavan et al.). |
| Partner occupancy | **Apo** vs. **Holo** | **Apo:** no minibinder or receptor present in the simulation. **Holo:** a minibinder (such as `DP4_15715` or `DP4_14464`) or native partner is physically bound. |

## Operation 1: Alchemical Affinity Optimization (`single_site_rbfe/`)

This operation asks whether charge-neutral point mutations can improve binding affinity on our broadest callout, `DP4_14464`, bound to the trimmed folded `HB3VAR03 502-719` core. Using `pmx` `AMBER99SB*-ILDN` hybrid topologies across `16` or `18` equilibrium $\lambda$ windows (`5 ns` per window, analyzed via `gmx bar` and trapezoidal TI), we completed Round 1 (`S94A`, `T87N`, `L50Y`), most of Round 2 (`L50M`, `N97L`, and `L90Q` free leg), and the sequential double mutant (`L50M -> L50M+T87N`). Summary CSVs live in `single_site_rbfe/06_metrics/`. The immediate open task is finishing `lam17` of `L90Q/complex` (`<= 2 h` `axshort`), followed optionally by extending `N97L/complex` to `10 ns`.

## Operation 2: Conformational Free Energy of Headgroup Opening (`apo_open_to_closed_us/`, `holo_open_to_closed_us/`)

This operation uses umbrella sampling and the six-dimensional swarms-of-trajectories string method (STSM) on intact `HB3VAR03 1-719` to characterize how the headgroup switches between the open (`8C44`/`8VDL`-like) and closed (`8C3Y`-like) conformations and how minibinder binding alters that free-energy landscape.

1. **`apo_open_to_closed_us/` (complete):** `21`-window 1D flat-bottom WHAM profile (`manual_us_pmf_s_epi.csv`), `16`-iteration 6D STSM minimum free-energy pathway (`stsm_string_iter_16.csv`), and `21 + 4` left-extended 6D string US windows (`w_m4..w21`).
2. **`holo_open_to_closed_us/` (complete):** `25`-window (`w_m4..w21`) 4D pocket-only holo (`+ DP4_15715`) umbrella sampling along `inputs/string_iter_16_ext25.csv` (`k_pocket = 1000 kJ/mol/nm^2`, `10 ns` per window), leaving `NTS-DBLalpha1.7` and `DP4_15715` unrestrained to compare directly against the apo 4D-pocket-projected PMF. Compact CSVs live in `holo_open_to_closed_us/06_metrics/`.
3. **Future mechanistic legs:** Repeating the holo PMF for additional binders, testing intact `1-1168` constructs including downstream `DBLbeta3`, or running physical separation PMFs with orientational restraints to estimate absolute $\Delta G_{\mathrm{bind}}(\mathrm{open})$.
