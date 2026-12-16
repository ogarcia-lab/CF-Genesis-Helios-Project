# `hb3var03_1_719__apo_closed`

Apo explicit-solvent GROMACS simulation of intact HB3VAR03 `NTS-DBLalpha-CIDRalpha1.4` (`residues 1-719`, `719 aa`, `16` verified intramolecular disulfides) initialized from the closed AlphaFold3 conformation (`seed-3_sample-0/model.cif` from `pilot5_20ns/af3_native`, with Chain B `DP4_15715` stripped).

Starting geometric observables in the input coordinate file:

| Observable | Value |
| :--- | :--- |
| Full-headgroup CA-RMSD vs. cryo-EM `8C3Y` | `1.86 A` |
| `CA(F655)-CA(E666)` helix spacing | `15.7 A` |
| `D652` / `F655` min distance to `NTS-DBLalpha` (`1-467`) | `6.9 A` / `6.1 A` |
| `648-678` EB/EBS CA-RMSD vs. `8VDL` | `3.99 A` |

Cluster execution populates three ignored subdirectories under this directory: `00-prep/`, `01-em+equi/`, and `02-MD/`.
