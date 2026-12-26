# Round 3: concerted hydride transfer for (4R)-HNE (reactive pose, HNE:C9 free)

Protocol per parent instruction: relaxed scan of aldehyde-H...NAD C4N 2.3 -> 1.3 A from the round-2 connected reactant (run2/RC.opt.xyz), nothing else restrained, 25 steps/point cap, B3LYP-D3BJ/def2-SVP/C-PCM(eps=4) reduced grid; then free optimisation of the last point; TZVP single points on the scan maximum and product. The scan coordinate is atoms 59 (HNE:C1-H) - 42 (NAD:C4N).

## Scan profile (energies Eh, dE vs the 2.3 A point and vs connected reactant RC = -2043.170150 Eh)
| H..C4N | E | dE vs scan00 | dE vs RC | conv | S-C1 | C1-H | C1-O1 | S-C4N |
|---|---|---|---|---|---|---|---|---|
| 2.30 | -2043.16865490 | 0.00 | +0.94 | True | 3.28 | 1.12 | 1.23 | 4.02 |
| 2.00 | -2043.16393014 | +2.96 | +3.90 | True | 3.23 | 1.12 | 1.23 | 4.04 |
| 1.80 | -2043.15728006 | +7.14 | +8.08 | True | 3.14 | 1.13 | 1.23 | 4.01 |
| 1.60 | -2043.14655645 | +13.87 | +14.81 | False(step cap) | 2.93 | 1.15 | 1.23 | 3.92 |
| 1.50 | -2043.13960814 | +18.23 | +19.17 | True | 2.68 | 1.18 | 1.23 | 3.82 |
| 1.45 | -2043.13592822 | +20.54 | +21.48 | True | 2.57 | 1.20 | 1.23 | 3.77 |
| 1.40 | -2043.13245347 | +22.72 | +23.66 | True | 2.41 | 1.23 | 1.24 | 3.70 |
| 1.35 | -2043.13257378 | +22.64 | +23.58 | True | 1.99 | 1.32 | 1.26 | 3.55 |
| 1.30 | -2043.14120388 | +17.23 | +18.17 | False(step cap) | 1.80 | 2.35 | 1.22 | 4.00 |

Interior maximum at H..C4N 1.40 A. The mechanism is CONCERTED exactly as the acrolein worker found: as the hydride coordinate shortens, S-C1 closes by itself (3.28 -> 2.41 A at the max -> 1.80 A at 1.3) with no restraint on it; C1-H stretches through the max (1.12 -> 1.23 -> broken). At the maximum the system is best described as a thiohemiacetal-like species mid-hydride-transfer (S-C1 2.41 still closing, C1-H 1.23 stretching, C1-O1 1.24). No thiolate-NAD collapse anywhere (S-C4N 3.5-4.0 throughout).

## Product: thioester (4R-HNE acyl-enzyme) + NADH model
Free optimisation of the 1.30 A point, 35 steps, energy-converged (<0.5 kcal/mol drift over last steps) but not formally gradient-converged:
E = -2043.18666125 Eh = -10.4 kcal/mol vs RC. Geometry: S-C1 1.79 (thioester), transferred H on NAD C4N at 1.10 A (C1..H 3.1), i.e. NADH model formed; carbonyl O leaves the oxyanion hole (O1-ND2 ~5.0) as expected for a thioester C=O.

## def2-TZVP single points (vs RC, kcal/mol)
| state | B3LYP-D3BJ/TZVP | wB97X-D3BJ/TZVP |
|---|---|---|
| scan maximum (1.40 A) — UPPER BOUND, not a TS | +25.2 | +29.2 |
| product thioester+NADH | -9.9 | -17.8 |

Caveat: the HMAX single point is on the constrained scan geometry, so the true TS barrier is <= these values; the scan itself is an upper bound on the minimum-energy path since each point is only partially relaxed (chained relaxation drift).

## Comparison with acrolein (parent's numbers)
Acrolein scan max +14.5, product -13.3 kcal/mol. HNE scan max +23.7 (SVP level, vs connected reactant), product -10.4. HNE oxidation is feasible but substantially slower/higher-barrier than acrolein — and the enal Michael/Michael-adduct competition (round 2: adduct thermoneutral-to-downhill) is correspondingly more important.

## TS attempt / frequencies
Analytic Hessian at the scan-maximum geometry SUCCEEDED (run3/TS14.guess.hessian.npy; first-ever completed Hessian in this project — the pcm.py d2S patch + cuTENSOR holds; also required a one-line fix of a pyscf-nist API name in common.py). Partial-Hessian frequency analysis (frozen atoms projected out): one large imaginary mode -315 cm-1 dominated by NAD:C4N / HNE:C1 / HNE:C1-H / CYS340:SG — the intended concerted reaction coordinate — plus soft conformational imaginary modes (-76, -68, -41, -37, -22 cm-1) on the HNE C4-OH torsion, the Glu306 OE2-H orientation and other floppy degrees of freedom; these are expected at a constrained scan geometry and are not reaction-coordinate modes. This mirrors the parent SSA TS pattern (one large + soft modes), but at lower magnitude because the scan geometry is not stationary perpendicular to the scan coordinate.
The downstream TS optimisation through pyscf's geometric_solver hessian='file:' path FAILED: pyscf recomputes the Hessian internally regardless and crashes inside gpu4pyscf (cupy dtype-object error); a restart without the file Hessian (run3/TSx.out, tsopt3.py) was launched; geomeTRIC with transition=True then chose to compute its own exact initial Hessian, which was still in progress when the ~10 h budget cap arrived. TS optimisation therefore did not complete and no validated TS exists. Per the pre-agreed fallback, the scan maximum at H..C4N 1.40 A stands as a LABELLED UPPER BOUND (+23.7 kcal/mol vs connected reactant at the opt level; +25.2 B3LYP-D3BJ/def2-TZVP; +29.2 wB97X-D3BJ/def2-TZVP), NOT a TS. The scan06 Hessian analysis (one large -315 cm-1 reaction-coordinate mode + soft conformational modes) indicates the maximum region is chemically the right TS region, but strict validation (converged TS opt, exactly one intended imaginary mode, +/- endpoint relaxations) was NOT achieved.

## Additional failure/bug notes for the record
- pyscf geometric_solver hessian='file:' path recomputes the analytic Hessian internally regardless of the file and crashes inside gpu4pyscf (cupy Unsupported dtype object) — do not use it; the saved scan06 Hessian could not be fed in through that API.
- common.py had a pyscf-nist API bug (nist.AMU2KG absent) now fixed to the CODATA literal; this crash wasted one completed 2.2 h Hessian before the fix.
- scan03 (1.6 A) and scan08 (1.3 A) hit the 25-step cap unconverged; all other scan points formally converged.
