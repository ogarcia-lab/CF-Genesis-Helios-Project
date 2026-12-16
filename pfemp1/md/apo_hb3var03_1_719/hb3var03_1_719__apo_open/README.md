# `hb3var03_1_719__apo_open`

Apo explicit-solvent GROMACS simulation of intact HB3VAR03 `NTS-DBLalpha-CIDRalpha1.4` (`residues 1-719`, `719 aa`, `16` verified intramolecular disulfides) initialized from the open AlphaFold3 conformation (`seed-1_sample-0/model.cif` from `pilot5_20ns/af3_native`, with Chain B `DP4_15715` stripped).

Starting geometric observables in the input coordinate file:

| Observable | Value |
| :--- | :--- |
| `648-678` EB/EBS CA-RMSD vs. `8VDL` | `1.19 A` |
| `CA(F655)-CA(E666)` helix spacing | `8.6 A` |
| `D652` / `F655` min distance to `NTS-DBLalpha` (`1-467`) | `17.6 A` / `12.9 A` |
| `NTS-DBLalpha` (`1-467`) centroid shift vs. closed state | `11.7 A` |

Cluster execution populates three ignored subdirectories under this directory: `00-prep/`, `01-em+equi/`, and `02-MD/`.
