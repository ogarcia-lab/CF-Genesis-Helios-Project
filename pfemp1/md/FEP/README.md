# Free-Energy and Enhanced-Sampling Simulations (`pfemp1/md/FEP`)

This directory organizes enhanced-sampling free-energy calculations for HB3VAR03 PfEMP1 headgroup conformational opening and minibinder binding.

## Planned Thermodynamic Legs

1. **`apo_open_to_closed_us/` (staged):** Potential of mean force (PMF) for the `HB3VAR03 1-719` headgroup transition from the `8VDL`-like open pocket to the `8C3Y`-like closed state without a binder present (`20` umbrella windows x `10 ns`), yielding the conformational reorganization free energy $\Delta G_{\mathrm{conf}}^{\mathrm{apo}}(\mathrm{open} \to \mathrm{closed})$.
2. **Future ligand legs:** Repeating the open-to-closed umbrella PMF with `DP4_15715` bound, or running a physical separation PMF with orientational and conformational restraints in the open state to quantify $\Delta G_{\mathrm{bind}}(\mathrm{open})$.
