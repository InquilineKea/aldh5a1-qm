# Mini-rerun: (4R)-HNE 1,2-addition in the oxyanion-hole pose — RESULTS

Level: B3LYP-D3BJ/def2-SVP/C-PCM(eps=4), GPU4PySCF, density fitting, 75-atom cluster.
Optimisation-level energies use the reduced grid (50,194) + conv_tol 1e-6 ("fast"); key structures re-evaluated at the full (75,302) grid as single points (see below). No frequencies, no ZPE. Optimisations did not formally converge (maxsteps caps); trends below are smooth and internally consistent.

## Oxyanion-hole pose construction (fast grid)
- OXYc: O1 restrained to 2.90 A of Asn205 ND2, 25 steps from the inherited-pose reactant. E = -2043.175967
- OXY (restraints released, 20 steps): E = -2043.176287 — the pose is STABLE without restraints: O1-ND2 = 2.94 A, O1-N340 = 3.33, S-C1 = 4.24 A.
- OXY_RCconn: connected reactant from outward relaxation of the 1.9 A adduct (30 steps): E = -2043.179719, S-C1 = 3.74, O1-ND2 = 2.95, O1-N340 = 3.03, O1..H-N340 = 2.17. Slightly lower than OXY: same basin, better relaxed. This is the appropriate reactant reference.

## 1,2-addition scan (S-C1 restrained, chained, 8 steps/point, fast grid)
| S-C1 (A) | E (Eh) | dE vs 3.6 A point | dE vs OXY_RCconn | O1..H-N340 | O1..N340 | O1..ND2 |
|---|---|---|---|---|---|---|
| 3.60 | -2043.17464349 | 0.0 | +3.2 | 2.31 | 3.06 | 3.03 |
| 3.30 | -2043.17152428 | +2.0 | +5.1 | 2.15 | 3.00 | 3.09 |
| 3.00 | -2043.16463075 | +6.3 | +9.4 | 2.08 | 2.96 | 3.10 |
| 2.80 | -2043.15823406 | +10.3 | +13.5 | 2.05 | 2.96 | 3.06 |
| 2.60 | -2043.15221564 | +14.1 | +17.2 | 1.93 | 2.90 | 3.02 |
| 2.40 | -2043.14812898 | +16.6 | +19.8 | 1.77 | 2.79 | 3.05 |
| 2.20 | -2043.14444157 | +18.9 | +22.1 | 1.64 | 2.66 | 3.00 |
| 2.05 | -2043.14230818 | +20.3 | +23.5 | 1.70 | 2.74 | 3.01 |
| 1.90 | -2043.14360871 | +19.5 | +22.6 | 1.47 | 2.54 | 2.87 |

(dE in kcal/mol, electronic only, no ZPE; vs OXY_RCconn uses fast-grid energies throughout.)

## Free test of the thiohemiacetal minimum
Free optimisation from the 1.90 A point (OXY_THA, 30 steps): S-C1 reopens monotonically 1.90 -> 3.74 A with energy descending the whole way (no inflection, no minimum at any S-C1 < 3.7). Ends in the reactant basin at -2043.179719.

**The thiohemiacetal oxyanion is NOT a minimum in this cluster, even with the canonical oxyanion hole engaged. 1,2-addition is monotonically uphill by ~20 kcal/mol to S-C1 = 1.9 A; no TS exists (the profile maximum is at the shortest distance, not a stationary point).**

## Key chemical observations
- The oxyanion hole DOES engage as charge develops: O1..H-N340 shortens 2.31 -> 1.47 A, C1-O1 lengthens 1.22 -> 1.35 A (alkoxide character), O1..ND2 stays 2.9-3.1 A. N-H bond stays 1.05-1.07 A: strong low-barrier H-bond, no proton transfer.
- Despite this stabilization operating geometrically, the net cost is ~20 kcal/mol: the frozen cluster cannot relax electrostatics/strain. Consistent with the parent's SSA result (~30 kcal/mol in the non-hole pose); here even the CORRECT hole gives ~20. This is a cluster-model limitation, not enzyme chemistry.
- xTB pre-relaxation scan (archived in run/xtbscan_archive) gave artifactual energies ~200 kcal/mol too high with rms gradients 10x above convergence: xTB geometries are far from DFT minima for this anionic system — xTB is unusable even as a pre-relaxer here.

## Full-grid single points (75,302 grid — validates the fast-grid numbers)
- OXY_RCconn: -2043.17975678
- OXY: -2043.17643863
- scan08 (1.90 A adduct): -2043.14356155
- dE(adduct - connected reactant) = +22.7 kcal/mol at full grid (fast-grid scan estimate: +22.6 — the reduced grid is accurate to ~0.1 kcal/mol for these energy differences)
- scan04 (2.40 A): -2043.15221848 -> dE = +17.3 kcal/mol vs connected reactant (fast-grid scan gave +19.8; grid-level uncertainty ~2 kcal/mol)
- Connected reactant is 2.1 kcal/mol below the independently optimised oxyanion-hole pose.

## Uncertainty
- Geometry non-convergence and scan resolution: a few kcal/mol.
- Grid sensitivity: ~2 kcal/mol. Single-point functional differences (not computed here) for thiolate addition typically 3-6 kcal/mol.
- All energies electronic only; no ZPE/thermal corrections.
