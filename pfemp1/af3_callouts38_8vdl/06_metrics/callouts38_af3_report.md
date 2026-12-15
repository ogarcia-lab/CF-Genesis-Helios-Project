# AlphaFold3 Complex Analysis for the 38 Callout Minibinders

Evaluated 38 of 38 callout complexes from `05_af3/outputs/complexes` against HB3VAR03 CIDRalpha1.4 (252-aa `cidra1-4-hb3var03-hb3`, mapped at offset `-467` to crystal `8VDL` Chain C). Heavy-atom contacts use a `4.5` A cutoff, and binder reference RMSD uses `none`.

## Group Comparison Across Assay Callout Categories

| Status group | n (ok/total) | Chain A med pLDDT | EB/EBS RMSD (A) | Chain B med pLDDT | Med ipTM | Med mean iPAE | Triad >=2/3 | C7 competitive | C7 adjacent | Off-target |
|---|---|---|---|---|---|---|---|---|---|---|
| `breadth_CIDRa1.4+>=3of5` | 18/18 | 92.5 | 1.21 | 96.9 | 0.91 | 7.84 | 18/18 | 18/18 | 0/18 | 0/18 |
| `topFC_CIDRa1.4` | 10/10 | 92.8 | 1.20 | 97.2 | 0.92 | 8.43 | 10/10 | 10/10 | 0/10 | 0/10 |
| `topFC_CIDRa1.1` | 10/10 | 92.1 | 1.24 | 95.5 | 0.84 | 9.33 | 9/10 | 10/10 | 0/10 | 0/10 |

## Top Ranked Complexes

| Rank | Design | Status | Class | ipTM | Rank score | Mean iPAE | Min hotspot PAE | Triad (0-3) | Win 651-670 | C7 epi (13) | Fab C7 clashes (<2.5A) | Chain A pLDDT | EB RMSD (A) | Pose med RMSD (A) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | `DP4_15527` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.940 | 0.970 | 6.954 | 0.900 | 3/3 (F655;F656;E666) | 10/20 | 8/13 | 417 | 93.84 | 1.182 | 0.341 |
| 2 | `DP4_18742` | `topFC_CIDRa1.4` | `c7_competitive` | 0.940 | 0.970 | 7.221 | 1.000 | 3/3 (F655;F656;E666) | 11/20 | 9/13 | 429 | 93.71 | 1.252 | 0.236 |
| 3 | `DP4_20140` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.940 | 0.970 | 6.905 | 1.000 | 3/3 (F655;F656;E666) | 12/20 | 9/13 | 337 | 93.76 | 1.233 | 0.321 |
| 4 | `DP4_18608` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.930 | 0.960 | 7.511 | 0.950 | 3/3 (F655;F656;E666) | 14/20 | 9/13 | 449 | 91.97 | 1.181 | 0.208 |
| 5 | `DP4_14487` | `topFC_CIDRa1.4` | `c7_competitive` | 0.930 | 0.950 | 9.007 | 0.950 | 3/3 (F655;F656;E666) | 14/20 | 9/13 | 397 | 93.13 | 1.201 | 0.336 |
| 6 | `DP4_14891` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.930 | 0.950 | 7.766 | 0.900 | 3/3 (F655;F656;E666) | 9/20 | 8/13 | 401 | 92.43 | 1.204 | 0.337 |
| 7 | `DP4_15201` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.930 | 0.950 | 7.653 | 0.950 | 3/3 (F655;F656;E666) | 14/20 | 9/13 | 464 | 92.67 | 1.223 | 0.298 |
| 8 | `DP4_16370` | `topFC_CIDRa1.4` | `c7_competitive` | 0.930 | 0.950 | 6.634 | 1.000 | 3/3 (F655;F656;E666) | 9/20 | 9/13 | 368 | 92.81 | 1.274 | 0.243 |
| 9 | `DP4_14288` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.920 | 0.950 | 6.604 | 0.950 | 3/3 (F655;F656;E666) | 10/20 | 9/13 | 488 | 92.93 | 1.209 | 0.593 |
| 10 | `DP4_14634` | `topFC_CIDRa1.4` | `c7_competitive` | 0.920 | 0.950 | 7.720 | 0.950 | 3/3 (F655;F656;E666) | 13/20 | 10/13 | 432 | 91.62 | 1.191 | 1.030 |
| 11 | `DP4_14981` | `topFC_CIDRa1.4` | `c7_competitive` | 0.920 | 0.940 | 8.597 | 1.150 | 3/3 (F655;F656;E666) | 15/20 | 11/13 | 571 | 92.18 | 1.282 | 0.303 |
| 12 | `DP4_17304` | `topFC_CIDRa1.4` | `c7_competitive` | 0.920 | 0.940 | 8.185 | 1.000 | 3/3 (F655;F656;E666) | 10/20 | 9/13 | 599 | 93.22 | 1.296 | 0.363 |
| 13 | `DP4_20011` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.920 | 0.940 | 7.541 | 1.100 | 3/3 (F655;F656;E666) | 10/20 | 9/13 | 347 | 93.07 | 1.268 | 0.499 |
| 14 | `DP4_14411` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.910 | 0.950 | 8.433 | 1.000 | 3/3 (F655;F656;E666) | 14/20 | 9/13 | 389 | 92.51 | 1.171 | 0.303 |
| 15 | `DP4_18945` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.910 | 0.930 | 7.372 | 1.100 | 3/3 (F655;F656;E666) | 10/20 | 9/13 | 446 | 92.41 | 1.217 | 0.460 |
| 16 | `DP4_18686` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.900 | 0.930 | 7.313 | 1.300 | 3/3 (F655;F656;E666) | 9/20 | 9/13 | 419 | 92.43 | 1.244 | 0.333 |
| 17 | `DP4_26205` | `topFC_CIDRa1.1` | `c7_competitive` | 0.900 | 0.930 | 7.011 | 1.100 | 3/3 (F655;F656;E666) | 11/20 | 9/13 | 435 | 93.59 | 1.235 | 0.471 |
| 18 | `DP4_14925` | `topFC_CIDRa1.4` | `c7_competitive` | 0.900 | 0.920 | 8.254 | 1.100 | 3/3 (F655;F656;E666) | 10/20 | 9/13 | 491 | 92.71 | 1.202 | 0.632 |
| 19 | `DP4_15715` | `topFC_CIDRa1.4` | `c7_competitive` | 0.900 | 0.920 | 9.310 | 1.100 | 3/3 (F655;F656;E666) | 12/20 | 9/13 | 531 | 91.62 | 1.159 | 0.411 |
| 20 | `DP4_16379` | `breadth_CIDRa1.4+>=3of5` | `c7_competitive` | 0.900 | 0.920 | 8.582 | 1.250 | 3/3 (F655;F656;E666) | 10/20 | 8/13 | 475 | 92.88 | 1.171 | 0.638 |

