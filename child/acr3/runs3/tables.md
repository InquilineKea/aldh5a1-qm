| structure | file | E(B3LYP-D3BJ/SVP) / Eh | dE | ZPE / Eh | Gvib corr / Eh | d(E+ZPE) | d(E+Gvib) | n_imag | lowest freqs / cm-1 | Hessian |
|---|---|---|---|---|---|---|---|---|---|---|
| RC-CRO (reference) | CRO_RC2.opt.xyz | -1771.57281542 | 0.00 | 0.394219 | 0.371137 | -0.00 | 0.00 | 0 | 22, 26, 27 | analytic (GPU4PySCF) |
| RC-CRO-0 (first opt, methyl saddle) | CRO_RC.opt.xyz | -1771.56995423 | 1.80 | 0.393567 | 0.371814 | 1.39 | 2.22 | 1 | -180, -9, 17 | analytic (GPU4PySCF) |
| RC-R-CRO (p from hydride TS) | CRO_HT.TS2p.opt.xyz | -1771.56977432 | 1.91 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| RC-R-CRO free (from THA-c) | CRO_THA.opt.xyz | -1771.56964403 | 1.99 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| THA-c (S-C1 fixed 1.95) | CRO_THAcR.opt.xyz | -1771.56105895 | 7.38 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| HT guess (H-C4N 1.399, C1-H 1.281 fixed) | CRO_HT.relaxR.opt.xyz | -1771.54415516 | 17.98 | 0.390001 | 0.368697 | 15.34 | 16.45 | 1 | -899, 13, 22 | analytic (GPU4PySCF) |
| TS-HT-CRO (1st, 2 imag) | CRO_HT.TS.opt.xyz | -1771.54408720 | 18.03 | 0.390167 | 0.369843 | 15.48 | 17.22 | 2 | -851, -23, 29 | analytic (GPU4PySCF) |
| TS-HT2-CRO (2 imag, unvalidated) | CRO_HT.TS2.opt.xyz | -1771.54409391 | 18.02 | 0.390180 | 0.369857 | 15.49 | 17.22 | 2 | -849, -32, 29 | analytic (GPU4PySCF) |
| THIOESTER-CRO (m from hydride TS) | CRO_HT.TS2m.opt.xyz | -1771.59303336 | -12.69 | 0.394180 | 0.371495 | -12.71 | -12.46 | 0 | 22, 23, 38 | analytic (GPU4PySCF) |
| RC-M-CRO (m from Michael TS) | CRO_14.TS2m.opt.xyz | -1771.57086888 | 1.22 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| Michael guess (S-C3 fixed 2.375) | CRO_14.relax.opt.xyz | -1771.55502399 | 11.16 | 0.394143 | 0.372656 | 11.12 | 12.12 | 1 | -150, 23, 27 | analytic (GPU4PySCF) |
| TS-M-CRO | CRO_14.TS2.opt.xyz | -1771.55495900 | 11.21 | 0.394214 | 0.372771 | 11.20 | 12.23 | 1 | -180, 28, 31 | analytic (GPU4PySCF) |
| ENOL-CRO (p from Michael TS) | CRO_14.TS2p.opt.xyz | -1771.56106854 | 7.37 | 0.395731 | 0.374425 | 8.32 | 9.43 | 0 | 31, 34, 38 | analytic (GPU4PySCF) |

| structure | S-C1 | S-C3 | S-C4N(NAD) | H(C1)-C4N | C1-O1 | O1-Asn205 ND2 | O1-Cys340 N |
|---|---|---|---|---|---|---|---|
| RC-CRO (reference) | 3.19 | 3.74 | 4.15 | 4.56 | 1.23 | 4.83 | 3.20 |
| RC-CRO-0 (first opt, methyl saddle) | 3.21 | 3.76 | 4.11 | 4.51 | 1.23 | 5.11 | 3.17 |
| RC-R-CRO (p from hydride TS) | 3.46 | 3.94 | 3.90 | 2.73 | 1.23 | 2.98 | 3.01 |
| RC-R-CRO free (from THA-c) | 3.40 | 4.08 | 3.89 | 2.73 | 1.23 | 2.96 | 3.05 |
| THA-c (S-C1 fixed 1.95) | 1.95 | 3.71 | 4.25 | 2.40 | 1.33 | 3.04 | 2.64 |
| HT guess (H-C4N 1.399, C1-H 1.281 fixed) | 1.95 | 3.26 | 3.64 | 1.40 | 1.26 | 4.52 | 2.69 |
| TS-HT-CRO (1st, 2 imag) | 1.96 | 3.30 | 3.66 | 1.42 | 1.26 | 4.43 | 2.68 |
| TS-HT2-CRO (2 imag, unvalidated) | 1.96 | 3.30 | 3.66 | 1.42 | 1.26 | 4.43 | 2.68 |
| THIOESTER-CRO (m from hydride TS) | 1.81 | 3.10 | 4.82 | 1.11 | 1.22 | 4.53 | 2.80 |
| RC-M-CRO (m from Michael TS) | 4.39 | 3.36 | 4.14 | 3.94 | 1.22 | 5.68 | 5.95 |
| Michael guess (S-C3 fixed 2.375) | 4.16 | 2.38 | 4.92 | 4.21 | 1.25 | 5.11 | 4.62 |
| TS-M-CRO | 4.14 | 2.34 | 4.96 | 4.21 | 1.25 | 5.11 | 4.60 |
| ENOL-CRO (p from Michael TS) | 3.89 | 1.91 | 5.19 | 3.93 | 1.27 | 5.61 | 4.57 |

| structure | b3lyp-d3bj/def2-tzvp / Eh | dE | m062x/def2-tzvp / Eh | dE | pbe0-d3bj/def2-tzvp / Eh | dE | wb97x-d3bj/def2-tzvp / Eh | dE |
|---|---|---|---|---|---|---|---|---|
| RC-CRO (reference) | -1773.27860234 | 0.00 | -1772.52985462 | 0.00 | -1771.46997868 | 0.00 | -1773.64734527 | 0.00 |
| RC-CRO-0 (first opt, methyl saddle) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| RC-R-CRO (p from hydride TS) | -1773.27564724 | 1.85 | -1772.52322366 | 4.16 | -1771.46785464 | 1.33 | -1773.64135673 | 3.76 |
| RC-R-CRO free (from THA-c) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| THA-c (S-C1 fixed 1.95) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| HT guess (H-C4N 1.399, C1-H 1.281 fixed) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TS-HT-CRO (1st, 2 imag) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TS-HT2-CRO (2 imag, unvalidated) | -1773.24753032 | 19.50 | -1772.49312543 | 23.05 | -1771.44694442 | 14.45 | -1773.61160050 | 22.43 |
| THIOESTER-CRO (m from hydride TS) | -1773.29612086 | -10.99 | -1772.55320471 | -14.65 | -1771.49495693 | -15.67 | -1773.67515872 | -17.45 |
| RC-M-CRO (m from Michael TS) | -1773.27752367 | 0.68 | -1772.52983953 | 0.01 | -1771.46950881 | 0.29 | -1773.64716742 | 0.11 |
| Michael guess (S-C3 fixed 2.375) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TS-M-CRO | -1773.26125935 | 10.88 | -1772.50996427 | 12.48 | -1771.45472329 | 9.57 | -1773.62609483 | 13.33 |
| ENOL-CRO (p from Michael TS) | -1773.26749914 | 6.97 | -1772.52023230 | 6.04 | -1771.46538591 | 2.88 | -1773.63992261 | 4.66 |
