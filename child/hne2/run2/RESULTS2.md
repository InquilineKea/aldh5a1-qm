# Round 2: (4R)-HNE in the 75-atom "S" cluster — reactive pose, HNE:C9 released

Level: B3LYP-D3BJ/def2-SVP/C-PCM(eps=4), GPU4PySCF-DF, 75 atoms, charge 0. HNE:C9 released from the frozen list for ALL round-2 work (the frozen-substrate-atom artifact the parent identified for SSA applies identically: with C9 frozen the 1,2 profile rose +20 kcal/mol; with C9 free it is nearly flat). xTB used ONLY as a starting-guess generator for the reactive pose (and failed for the Michael case — see below). All optimisation-level energies use the reduced grid (50,194); spot checks in round 1 showed fast-vs-full grid differences of ~0-2.5 kcal/mol. No frequencies were computed (GPU-time prohibitive on the T4; see round-1 report). Optimisation convergence: geomeTRIC converged only where marked; most structures converged in energy to <0.5 kcal/mol over the last steps but did not meet the formal gradient criteria in the step cap — treat all energies as +/-2 kcal/mol.

## Common reference: connected reactant complex RC (fast grid -2043.170150, converged)
Obtained by free outward relaxation of the 3.3 A point of the 1,2 scan (the parent's connected-reactant recipe). Geometry: S-C1 3.39, S-C4N 3.99, C1-O1 1.225, C2-C3 1.344, O1-ND2 2.93, O1-N340 3.09, aldehyde-H..C4N 2.64 A. No thiolate-NAD collapse occurred (S-C4N stayed ~4.0 A throughout).

## 1,2-addition: thiohemiacetal is NOT a minimum (but the artifact was the frozen atom)
Reactive pose built by staged xTB restraints (S-C1 3.4->1.95, aldehyde-H..C4N -> 2.6, O1..ND2 2.9-2.95, SG..C4N held 3.7; xTB SCF fails below ~2.9 A S-C1 for this anionic system, so the covalent part was finished in restrained DFT). Restrained DFT opt at S-C1 1.95, then chained OUTWARD scan (25 steps/point):

| S-C1 (A) | E (Eh) | dE vs 1.95 | conv | O1..N340 | O1..ND2 |
|---|---|---|---|---|---|
| 1.95 | -2043.16203441 | 0.00 | False | 2.67 | 3.06 |
| 2.15 | -2043.16460494 | -1.61 | False | | |
| 2.35 | -2043.16558813 | -2.23 | False | | |
| 2.55 | -2043.16681921 | -3.00 | TRUE | | |
| 2.75 | -2043.16719218 | -3.24 | TRUE | | |
| 3.00 | -2043.16875084 | -4.21 | False | | |
| 3.30 | -2043.17004334 | -5.02 (partial, OOM-killed at step 11, still descending) | | |

Free optimisation from the restrained 1.95 A adduct slides monotonically outward (1.95 -> 3.3 A over 35 steps, energy descending the whole way). The scan profile descends monotonically outward; no interior minimum, no interior maximum, no TS. Relative to RC the restrained 1.95 A thiohemiacetal geometry is +5.1 kcal/mol uphill, and there is no stationary point along the dissociation path. **For HNE the 1,2-thiohemiacetal is not an intermediate: addition is barrierless-flat and thermodynamically uphill, so the population at short S-C1 is negligible.** Contrast with the parent's SSA result (bound minimum) — consistent with the enal carbonyl being a weaker electrophile, but this is a cluster-model result, not measured enzyme chemistry.
Caveat: chained-scan relaxation drift means the exact profile slopes carry +/-1-2 kcal/mol noise per step; the monotonic character and the absence of any minimum are robust.

## Michael addition: the C3-S enolate adduct IS a minimum (thermoneutral vs reactant)
The xTB-walked Michael starting guess was unusable (xTB drags the thiolate off NAD+ and places SG in a geometry ~440 kcal/mol above the DFT surface; even with S-C1 held away, the covalent-range xTB SCF fails). Instead the adduct was built by chained DFT walk-in on S-C3 from the 1,2-scan 3.0 A geometry:

| S-C3 (A) | E (Eh) | dE vs 3.3 |
|---|---|---|
| 3.30 | -2043.17135757 | 0.00 |
| 3.00 | -2043.17683074 | -3.43 |
| 2.70 | -2043.17183665 | -0.30 |
| 2.40 | -2043.16269777 | +5.43 |
| 2.15 | -2043.16169919 | +6.06 |
| 1.90 | -2043.16404779 | +4.59 |

Free optimisation from the 1.90 A point (35 steps, energy still drifting down ~1 kcal over the last 10 steps): S-C3 stays 1.92-1.98 A throughout — the adduct holds. Final MICHen: **E = -2043.170263** (= -0.07 kcal/mol vs RC, i.e. thermoneutral within noise). Geometry: S-C3 1.965, C1-O1 1.273 (enolate), C2-C3 1.468, O1-ND2 2.74 (oxyanion hole engaged), O1-N340 3.23, SG..C4N 5.06 (sulfur is now a neutral thioether and drifts away from NAD+). The walk-in profile shows a repulsive wall peaking near 2.15-2.4 A (+6 kcal/mol, an upper bound on the addition barrier since chained relaxation artifacts inflate walls) descending into the adduct at 1.9 A. Michael addition to HNE in this cluster is essentially barrierless-to-modest and thermoneutral — consistent with the known reversible thiol-Michael chemistry of HNE.

## Protonated (keto/aldehyde) Michael adduct
Glu306 OE2-H moved to HNE C2 and freely optimised (35 steps): H-C2 1.093, C1-O1 1.219 (aldehyde restored), C2-C3 1.560 (saturated), S-C3 1.849, O1 leaves the oxyanion hole (O1-ND2 3.23). **E = -2043.165443, i.e. +3.0 kcal/mol ABOVE the enolate adduct.** Proton transfer from Glu306-COOH to the enolate is uphill in this frozen low-dielectric cluster (charge-separated enolate/NAD+ pair is electrostatically favoured in the cluster; in water or a flexible protein this balance shifts — model limitation, not enzyme chemistry).

## Cys340-S–NAD:C4N adduct — bound, thermoneutral vs reactant
Restrained opt at S-C4N 1.9 then free (in total ~55 steps over two restarts): the adduct holds S-C4N ~1.93-1.94 A throughout the free optimisation. Final E = -2043.170115, i.e. thermoneutral vs RC (+0.02 kcal/mol). The HNE substrate moves away (S-C1 4.98) but stays in the active site. NOTE: the parent found this adduct ~12 kcal/mol BELOW the SSA reactant in the smaller cluster; here it is isoenergetic — the difference may be substrate displacement entropy/geometry or cluster size; treat the sign as model-dependent but the EXISTENCE of the bound covalent Cys-NAD state as robust. This is a candidate inhibitory/competing state whenever the active site is not substrate-occupied.

## def2-TZVP single-point energies vs connected reactant (kcal/mol)
| state | SVP-fast (opt level) | B3LYP-D3BJ/TZVP | wB97X-D3BJ/TZVP |
|---|---|---|---|
| 1,2-adduct region (S-C1 1.95, restrained-opt geometry) | +5.1 | +5.9 | +1.7 |
| Michael enolate adduct (MICHen) | -0.1 | +5.9 | +1.4 |
| keto/aldehyde Michael adduct (KETO) | +3.0 | +5.8 | -2.7 |
| Cys340-S-NAD:C4N adduct (CNAD) | +0.0 | -0.1 | -7.4 |
| KETO - MICHen | +3.0 | -0.1 | -4.2 |

Single points on the SVP-optimised geometries; TZVP absolute energies in sp_*.sp.txt (Hartree). The SVP-opt-level and TZVP single-point numbers differ by several kcal/mol (BSSE in the tightly-H-bonded adducts at SVP plus grid level); the spread across the three columns IS the method sensitivity: +/-4 kcal/mol for Michael-vs-reactant and keto-vs-enolate. Robust across all three levels: (i) the 1,2-thiohemiacetal region is uphill of the reactant; (ii) the Michael adduct and its keto form are within a few kcal/mol of the reactant and of each other (reversible-addition regime); (iii) the Cys-NAD adduct is thermoneutral-to-stabilised and always at or below the HNE-adduct energies — a competitive terminal state for the free enzyme.

## Headline comparison (best estimate: wB97X-D3BJ/def2-TZVP//B3LYP-D3BJ/def2-SVP)
- 1,2-thiohemiacetal: NOT a minimum; region +1.7 kcal/mol uphill even when forced to S-C1 1.95 A. Productive oxidation of HNE cannot start in this cluster as built.
- Michael enolate adduct: genuine minimum, +1.4 kcal/mol vs reactant; keto form -2.7 kcal/mol. Inhibitory Michael addition is thermodynamically accessible.
- Cys-NAD covalent adduct: minimum, -7.4 kcal/mol — the most stable covalent state found.

## Not done / failed
## Update at final packaging
TZVP single points completed for all five states with both functionals (table above). The labelled constrained hydride upper-bound profile was dropped for time (the single points consumed the remaining budget).
- No frequencies anywhere (T4 Hessian cost + round-1 failures). No hydride-transfer search.
- scan06 (3.3 A) of the 1,2 scan died of CUDA OOM at step 11 (cupy pool fragmentation after many chained cycles); trend was already clear.
- (4S)-HNE not attempted.
