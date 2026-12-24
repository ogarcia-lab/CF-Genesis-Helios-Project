# Free-Energy and Enhanced-Sampling Simulations (`pfemp1/md/FEP`)

This directory organizes enhanced-sampling free-energy calculations for HB3VAR03 PfEMP1 headgroup conformational opening and minibinder binding.

## Planned Thermodynamic Legs

1. **`apo_open_to_closed_us/` (staged):** Potential of mean force (PMF) for the `HB3VAR03 1-719` headgroup transition from the `8VDL`-like open pocket to the `8C3Y`-like closed state without a binder present (`20` umbrella windows x `10 ns`), yielding the conformational reorganization free energy $\Delta G_{\mathrm{conf}}^{\mathrm{apo}}(\mathrm{open} \to \mathrm{closed})$.
2. **`single_site_rbfe/` (staged):** Charge-neutral single-site alchemical relative binding free energy (RBFE) calculations optimizing broad binder `DP4_14464` on the trimmed `HB3VAR03 502-719` core (`S94A` negative control, `T87N`, and `L50Y`; `pmx` `AMBER99SB*-ILDN` hybrid topologies, `16` equilibrium $\lambda$ windows $\times$ `5 ns` per leg, analyzed via `gmx bar` and trapezoidal TI).
3. **Future ligand legs:** Repeating the open-to-closed umbrella PMF with a lead binder bound, or running a physical separation PMF with orientational and conformational restraints in the open state to quantify $\Delta G_{\mathrm{bind}}(\mathrm{open})$.
