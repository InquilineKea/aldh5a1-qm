# Acrolein in the ALDH5A1 "S" cluster, phase 2 (runs2/): reactive pose, hydride transfer, common energy scale

All of this is computational extrapolation on a modelled pose (2W8Q frame, Cys340 SG from 2W8O, NAD+ from ALDH2 1O04, acrolein pose built by staged xTB restraints). It is not experimental evidence of turnover or inhibition in human ALDH5A1; the acrolein inhibition data that motivated the work are for rat SSADH.

Phase-1 results (inherited pose) are in RESULTS.md and runs/; nothing there was changed. Only B3LYP-D3BJ/def2-TZVP single points were added to five phase-1 structures (their .sp.json files gained one key).

## Methods
- Geometries, frequencies: B3LYP-D3BJ/def2-SVP, C-PCM eps 4, GPU4PySCF, density fitting; 11 cap atoms frozen (json).
- Hessians: analytic GPU4PySCF + C-PCM in a fresh process (cuTENSOR + pcm.py low-memory patch, patches/). Partial Hessian over non-frozen atoms. ZPE and Gvib (298 K, 100 cm-1 floor) from qm/common.py.
- The script's `n_imag` counts modes below -20 cm-1. Raw lowest frequencies are given so smaller negative values are visible.
- Minima: geomeTRIC with loosened thresholds (energy 1e-5, drms 1.2e-2, dmax 2.4e-2), as in phase 1. TS: qm/run_ts_cart.py (frozen-atom P-RFO/Bofill).
- Single points: B3LYP-D3BJ, PBE0-D3BJ, wB97X-D3BJ, M06-2X with def2-TZVP, same C-PCM.
- Reactive pose: qm/build_reactive.py (parent's 9-stage GFN2-xTB/ALPB recipe, fc 1.0, S...C4N held at 3.7 A). xtb 6.7.1 `$fix` combined with the restraints broke the cap bonds, so the frozen set was held with `$constrain atoms:` and superposed back on the original frozen coordinates.
- NAD adduct guess: qm/build_nadadduct.py (S...C4N restrained 3.3 -> 1.9 A in xTB), then free DFT optimisation.
- ADD-H clean-up: qm/displace_mode.py along the imaginary modes of runs/ACR_14H, then free optimisation (runs2/ACR_14H2).

## Reference
All relative energies are against **RC-12** = runs/ACR_12_free.opt.xyz (E = -1732.27019966 Eh): the lowest unconstrained reactant complex with a frequency calculation and no imaginary mode. The phase-1 "RC-low" (-1732.27034833 Eh, 0.09 kcal/mol lower) is an S-C3-constrained scan point, not a stationary point, so it is not used. The reactive-pose reactant RC-R is within 0.02 kcal/mol of RC-12 at B3LYP/SVP but 0.9-2.9 kcal/mol above it with def2-TZVP.

## Tables (kcal/mol unless stated)
| structure | file | E(B3LYP-D3BJ/SVP) / Eh | dE | ZPE / Eh | Gvib corr / Eh | d(E+ZPE) | d(E+Gvib) | n_imag | lowest freqs / cm-1 | Hessian |
|---|---|---|---|---|---|---|---|---|---|---|
| RC-12 (reference) | ACR_12_free.opt.xyz | -1732.27019966 | 0.00 | 0.365929 | 0.343851 | 0.00 | -0.00 | 0 | 11, 14, 29 | analytic (GPU4PySCF) |
| RC-R (rev from hydride TS) | ACR_R_HT.rev.opt.xyz | -1732.27019131 | 0.01 | 0.365202 | 0.344503 | -0.45 | 0.41 | 1 | -28, -12, 9 | analytic (GPU4PySCF) |
| RC-R2 (m from TS2) | ACR_R_HT.TS2m.opt.xyz | -1732.27018244 | 0.01 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| RC-R free (from THA-R) | ACR_R_THA.opt.xyz | -1732.27017157 | 0.02 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| THA-Rc (S-C1 fixed 1.95) | ACR_R_THAc.opt.xyz | -1732.26576492 | 2.78 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| HT scan max (H-C4N 1.40) | ACR_R_HT.scan05.opt.xyz | -1732.24618020 | 15.07 | 0.362019 | 0.344796 | 12.62 | 15.67 | 3 | -776, -34, -32 | analytic (GPU4PySCF) |
| TS-HT (1st, 2 imag) | ACR_R_HT.TS.opt.xyz | -1732.24703293 | 14.54 | 0.362264 | 0.343334 | 12.24 | 14.21 | 2 | -857, -25, 27 | analytic (GPU4PySCF) |
| TS-HT2 | ACR_R_HT.TS2.opt.xyz | -1732.24707649 | 14.51 | 0.362403 | 0.342612 | 12.30 | 13.73 | 1 | -867, 19, 33 | analytic (GPU4PySCF) |
| THIOESTER (fwd) | ACR_R_HT.fwd.opt.xyz | -1732.29132520 | -13.26 | 0.366077 | 0.346498 | -13.16 | -11.60 | 2 | -30, -25, 16 | analytic (GPU4PySCF) |
| THIOESTER2 (p from TS2) | ACR_R_HT.TS2p.opt.xyz | -1732.29127719 | -13.23 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| RC-M | ACR_14.fwd.opt.xyz | -1732.26681137 | 2.13 | 0.365694 | 0.343211 | 1.98 | 1.72 | 0 | 3, 10, 23 | analytic (GPU4PySCF) |
| TS-M | ACR_14.TS.opt.xyz | -1732.26014792 | 6.31 | 0.366193 | 0.345649 | 6.47 | 7.44 | 1 | -142, 17, 25 | analytic (GPU4PySCF) |
| ENOL | ACR_14.rev.opt.xyz | -1732.26816718 | 1.28 | 0.367962 | 0.347904 | 2.55 | 3.82 | 0 | 23, 30, 33 | analytic (GPU4PySCF) |
| ADD-H (old) | ACR_14H.opt.xyz | -1732.26842189 | 1.12 | 0.366774 | 0.348229 | 1.65 | 3.86 | 3 | -46, -29, -27 | analytic (GPU4PySCF) |
| ADD-H2 | ACR_14H2.opt.xyz | -1732.27176054 | -0.98 | 0.366767 | 0.347427 | -0.45 | 1.26 | 0 | -17, -11, 18 | analytic (GPU4PySCF) |
| NAD-ADD (Cys340-S-C4N) | ACR_NADadd.opt.xyz | -1732.27366010 | -2.17 | 0.365709 | 0.345559 | -2.31 | -1.10 | 1 | -30, -6, 24 | analytic (GPU4PySCF) |

| structure | S-C1 | S-C3 | S-C4N(NAD) | H(C1)-C4N | C1-O1 | O1-Asn205 ND2 | O1-Cys340 N |
|---|---|---|---|---|---|---|---|
| RC-12 (reference) | 3.16 | 3.74 | 4.12 | 4.56 | 1.22 | 5.15 | 3.13 |
| RC-R (rev from hydride TS) | 3.22 | 3.96 | 3.98 | 2.61 | 1.23 | 3.01 | 3.03 |
| RC-R2 (m from TS2) | 3.22 | 3.95 | 3.98 | 2.61 | 1.23 | 3.00 | 3.03 |
| RC-R free (from THA-R) | 3.19 | 3.96 | 3.99 | 2.60 | 1.23 | 3.01 | 3.06 |
| THA-Rc (S-C1 fixed 1.95) | 1.95 | 3.70 | 4.27 | 2.40 | 1.33 | 3.05 | 2.65 |
| HT scan max (H-C4N 1.40) | 1.96 | 3.39 | 3.64 | 1.40 | 1.27 | 3.92 | 2.66 |
| TS-HT (1st, 2 imag) | 1.95 | 3.32 | 3.65 | 1.40 | 1.26 | 4.22 | 2.67 |
| TS-HT2 | 1.95 | 3.31 | 3.65 | 1.40 | 1.26 | 4.31 | 2.67 |
| THIOESTER (fwd) | 1.80 | 3.09 | 4.80 | 1.11 | 1.22 | 4.88 | 2.84 |
| THIOESTER2 (p from TS2) | 1.80 | 3.09 | 4.79 | 1.11 | 1.22 | 4.92 | 2.84 |
| RC-M | 4.67 | 3.19 | 4.09 | 4.10 | 1.22 | 5.49 | 5.97 |
| TS-M | 4.22 | 2.37 | 4.87 | 4.18 | 1.25 | 5.16 | 4.74 |
| ENOL | 3.89 | 1.90 | 5.20 | 3.90 | 1.27 | 5.62 | 4.61 |
| ADD-H (old) | 3.58 | 1.83 | 5.17 | 4.84 | 1.22 | 6.93 | 2.99 |
| ADD-H2 | 3.58 | 1.83 | 5.15 | 4.95 | 1.21 | 7.85 | 3.16 |
| NAD-ADD (Cys340-S-C4N) | 4.64 | 4.87 | 1.92 | 5.64 | 1.22 | 3.00 | 3.08 |

| structure | b3lyp-d3bj/def2-tzvp / Eh | dE | m062x/def2-tzvp / Eh | dE | pbe0-d3bj/def2-tzvp / Eh | dE | wb97x-d3bj/def2-tzvp / Eh | dE |
|---|---|---|---|---|---|---|---|---|
| RC-12 (reference) | -1733.93542129 | 0.00 | -1733.21373474 | 0.00 | -1732.17873225 | 0.00 | -1734.28609436 | 0.00 |
| RC-R (rev from hydride TS) | -1733.93403354 | 0.87 | -1733.20904483 | 2.94 | -1732.17737332 | 0.85 | -1734.28243640 | 2.30 |
| RC-R2 (m from TS2) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| RC-R free (from THA-R) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| THA-Rc (S-C1 fixed 1.95) | -1733.92781674 | 4.77 | -1733.20766128 | 3.81 | -1732.17690621 | 1.15 | -1734.28202154 | 2.56 |
| HT scan max (H-C4N 1.40) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TS-HT (1st, 2 imag) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| TS-HT2 | -1733.90852608 | 16.88 | -1733.18088664 | 20.61 | -1732.16016896 | 11.65 | -1734.25466218 | 19.72 |
| THIOESTER (fwd) | -1733.95291140 | -10.98 | -1733.23734779 | -14.82 | -1732.20349383 | -15.54 | -1734.31444902 | -17.79 |
| THIOESTER2 (p from TS2) | n/a | n/a | n/a | n/a | n/a | n/a | n/a | n/a |
| RC-M | -1733.93293561 | 1.56 | -1733.21046663 | 2.05 | -1732.17676411 | 1.24 | -1734.28344263 | 1.66 |
| TS-M | -1733.92492387 | 6.59 | -1733.19905727 | 9.21 | -1732.17007372 | 5.43 | -1734.27019632 | 9.98 |
| ENOL | -1733.93246600 | 1.85 | -1733.21132955 | 1.51 | -1732.18267371 | -2.47 | -1734.28570633 | 0.24 |
| ADD-H (old) | n/a | n/a | -1733.21873644 | -3.14 | -1732.18887752 | -6.37 | -1734.30069492 | -9.16 |
| ADD-H2 | -1733.94456938 | -5.74 | -1733.22510927 | -7.14 | -1732.19385520 | -9.49 | -1734.30638033 | -12.73 |
| NAD-ADD (Cys340-S-C4N) | -1733.93785458 | -1.53 | -1733.22164076 | -4.96 | -1732.18842422 | -6.08 | -1734.29843380 | -7.74 |

Hydride-transfer scan (runs2/ACR_R_HT.scanNN, no S-C1 restraint), dE vs first point: H...C4N 2.00: 0.0; 1.80: +3.0; 1.60: +7.3; 1.50: +9.8; 1.45: +10.9; 1.40: +11.3; 1.35: falls to the thioester side (-1732.26748669 Eh). The first point is +3.8 kcal/mol above RC-R with S-C1 2.14 A.

## Findings
1. **Thiohemiacetal (reactive pose): not a minimum.** With S-C1 fixed at 1.95 A the oxygen sits in the oxyanion hole (O...ND2 3.05, O...N340 2.65 A, H...C4N 2.40 A), but free optimisation returns monotonically to RC-R (S...C1 3.19 A). No attack TS exists. The fixed point is +2.8 (B3LYP/SVP), +3.9 (B3LYP/TZVP), +0.9 (M06-2X), +0.3 (wB97X-D3BJ), +0.3 (PBE0) kcal/mol above RC-R (rev structure), so it is a shallow shoulder at every level tested, and a different functional for the geometry optimisation could give a shallow minimum. The separate 0.2 A outward S-C1 scan was not run because the free optimisation already gave the connected reactant without a barrier.
2. **Hydride transfer: validated TS (TS-HT2), concerted with S-C1 formation.** Converged; one imaginary mode, -867 cm-1, along C1-H...C4N; displaced relaxations reach RC-R (TS2m) and the thioester + NADH model (TS2p). Barrier vs RC-12: 14.5 (B3LYP/SVP), 16.9 (B3LYP/TZVP), 11.7 (PBE0), 19.7 (wB97X-D3BJ), 20.6 (M06-2X); d(E+ZPE) 12.3, d(E+Gvib) 13.7 at B3LYP/SVP. The first TS (TS-HT) had a second -25 cm-1 Glu306 carboxyl torsion and is superseded. The carbonyl O leaves Asn205 at the TS (O...ND2 4.3 A) and keeps only the Cys340 N-H contact.
3. **Thioester + NADH model:** -13.3 (B3LYP/SVP), -11.0 to -17.8 (TZVP functionals) vs RC-12.
4. **1,2 vs 1,4 on one scale (vs RC-12):** Michael TS-M 6.3 (B3LYP/SVP), 5.4-10.0 (TZVP) versus hydride TS 14.5 (B3LYP/SVP), 11.7-20.6 (TZVP). TS-M is lower by 6-11 kcal/mol with every functional. Products: thioester -11 to -18; C2-protonated Michael adduct ADD-H2 -1.0 (SVP), -5.7 to -12.7 (TZVP); enolate ENOL -2.5 to +1.9.
5. **ADD-H clean-up:** ADD-H2 is 2.1 kcal/mol below the old ADD-H and has no mode below -20 cm-1; two residual modes at -17 and -11 cm-1 remain (numerical-noise range for this soft cluster, but not strictly zero imaginary frequencies). The proton path from Glu306 to C2 is still not modelled (the proton was relocated).
6. **Cys340-S-C4N NAD adduct:** exists as a covalent state (S-C4N 1.92 A), -2.2 (B3LYP/SVP), -1.5 to -7.7 (TZVP) vs RC-12. It is less stable than the thioester and, with def2-TZVP, less stable than ADD-H2. It was reached only by restrained xTB construction; its formation barrier was not computed. In all unrestrained DFT runs of the reaction paths S...C4N stayed >= 3.6 A, i.e. the thiolate did not add to NAD spontaneously.

## Failures and unconfirmed points
- Thiohemiacetal oxyanion: no minimum, no attack TS (result, see 1).
- RC-R (rev): one residual imaginary mode -28 cm-1 (plus -12). Not a confirmed minimum. TS2m and "RC-R free" are the same structure; no frequencies run on them.
- Thioester (fwd): two residual imaginary modes, -30 and -25 cm-1. Not a confirmed minimum. TS2p is the same structure (0.03 kcal/mol higher); no frequencies.
- NAD adduct: one residual imaginary mode, -30 cm-1 (plus -6). Not a confirmed minimum.
- These residual modes are soft cap/side-chain torsions at the loosened optimisation thresholds; they were not cleaned up for lack of budget (each clean-up costs ~1.5 h opt + ~1 h Hessian).
- TS-HT2 and the TS2p/TS2m endpoints: TS-HT2 has def2-TZVP single points; the TS2p/TS2m endpoints do not (the equivalent fwd/rev structures do).
- Outward S-C1 scan from the thiohemiacetal: not run (no minimum to start from).
- Crotonaldehyde and trans-2-hexenal: not run.
- Wrong first attempts kept in runs2/ for the record: xTB stages with `$fix` (cap bonds broken).

## Uncertainty
- Functional spread on barriers: hydride TS 11.7-20.6, Michael TS 5.4-10.0 kcal/mol (def2-TZVP on B3LYP/SVP geometries).
- Reference choice: RC-R vs RC-12 differ by 0.0 (SVP) to 2.9 (M06-2X) kcal/mol; reactant conformers within ~2 kcal/mol exist (RC-M +2.1).
- Vibrational corrections come from partial Hessians with residual soft imaginary modes on several minima; treat d(E+Gvib) as +/- 1-2 kcal/mol. No conformational, translational or rotational entropy is included.
- 56-atom cluster with frozen caps and eps 4 continuum: no protein electrostatics, no sampling, the NAD model is N-methyl-nicotinamide, and the nicotinamide position is modelled. The ordering Michael < hydride transfer is specific to this model.
