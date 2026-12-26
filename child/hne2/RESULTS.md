# (4R)-HNE in the 75-atom "S" cluster — worker results (INCOMPLETE)

Level: B3LYP-D3BJ/def2-SVP/C-PCM(eps=4), GPU4PySCF, density fitting. GPU budget (~20 h) exhausted.
**No validated stationary point (minimum with frequencies, or TS) was obtained. No frequencies, ZPE or G corrections exist. Nothing below is a barrier or reaction energy.**

Scan points were run with QM_FAST=1 (grid 50x194, conv_tol 1e-6) and a cap of 7-ish optimisation steps per point; all are `converged=False`. Their energies are comparable only within one scan, not with R_RC (full grid).

## Structures on disk
| tag | what | E (Eh) | status | S-C1 | S-C3 | S-C4N | H-C4N | O1..N340 | O1..ND2(Asn205) |
|---|---|---|---|---|---|---|---|---|---|
| R_RC.opt | inherited-pose reactant complex | -2043.17477749 (full grid) | NOT converged (gradient criterion only); no frequencies | ~3.8 | ~5.1 | ~4.0 | ~3.2 | ~3.10 | ~4.22 |
| R_add12.scan00 | S-C1 = 3.20 restrained | -2043.17013811 | unconverged | 3.200 | 4.672 | 4.005 | 2.922 | 2.999 | 4.571 |
| scan01 | 2.80 | -2043.15949244 (+6.7) | unconverged | 2.800 | 4.229 | 4.133 | 2.666 | 2.958 | 4.552 |
| scan02 | 2.50 | -2043.15158536 (+11.6) | unconverged | 2.500 | 4.036 | 4.281 | 2.487 | 2.794 | 4.688 |
| scan03 | 2.30 | -2043.14679875 (+14.6) | unconverged | 2.300 | 3.903 | 4.311 | 2.559 | 2.796 | 4.769 |
| scan04 | 2.15 | -2043.14547639 (+15.5) | unconverged | 2.150 | 3.872 | 4.343 | 2.565 | 2.661 | 4.884 |
| scan05 | 2.00 | -2043.14996319 (+12.7) | unconverged | 2.000 | 3.953 | 4.137 | 2.377 | 2.634 | 4.932 |
| scan06 | 1.90 | -2043.15173957 (+11.5) | unconverged | 1.900 | 3.937 | 4.095 | 2.491 | 2.585 | 5.039 |
| R_THA (8 steps, killed) | free optimisation started from scan06 | -2043.16915007 at last step | killed, unconverged | 2.855 | 4.226 | 4.405 | 2.678 | 2.944 | 4.889 |
| R_mich.scan00-05 | S-C3 = 4.5,4.0,3.5,3.0,2.7,2.4 restrained | 0, +5.4, +14.7, +29.6, +44.6, +69.9 vs 4.5 point | unconverged, killed before 2.2/2.05/1.9 | 3.56..2.52 | as set | 4.05..4.21 | 3.03..2.40 | 3.17..3.04 | 3.93..3.64 |

Distances in Angstrom; relative energies in kcal/mol versus the first point of the same scan (uncorrected, unconverged).

## What can and cannot be said
- Thiolate did not add to NAD:C4N during the reactant optimisation (S-C4N stayed ~4.0 A).
- Inherited (SSA-aligned) pose, 1,2-addition: the restrained profile rises ~15 kcal/mol to S-C1 2.15 A and falls only ~4 kcal/mol by 1.90 A. A free optimisation from the 1.90 A point moved S-C1 back out to 2.86 A in 8 steps and was still dropping in energy: on this evidence the thiohemiacetal oxyanion is NOT a minimum in this pose (not proven: optimisation was not run to convergence). The carbonyl O moves away from Asn205 ND2 (4.6 -> 5.0 A) while closing on the Cys340 N (2.6 A): it is not in the canonical oxyanion hole, consistent with the parent's SSA finding. Treat as model deficiency, not enzyme energetics.
- Michael scan: the +70 kcal/mol at S-C3 2.4 A is NOT a physical profile. Steps of 0.3-0.5 A with 7 optimisation steps each left the structure strained (S-C1 was simultaneously compressed to 2.5 A; HNE C9 is frozen). It only shows that Cys340 SG cannot reach C3 in this pose without substantial substrate repositioning; no barrier estimate.

## Failed / not done
1. Reactant: optimisation not converged under the full criteria. Frequencies FAILED: analytic DF Hessian first died with cudaErrorMemoryAllocation; with reduced batch memory it was killed after 2 h 50 min in CPHF; the rerun with the parent's pcm.py patch + cutensor was also killed after several hours without output. No Hessian saved.
2. 1,2-addition TS: not attempted beyond the scan (no TS optimisation run). Thiohemiacetal minimum: not located (see above).
3. Hydride transfer, thioester: not started.
4. Michael TS, enolate, protonated adduct: not located (scan unusable).
5. Cys340-S-C4N adduct: not started.
6. TZVP single points: not started.
7. (4S)-HNE: not started.
- Oxyanion-hole pose and outward-relaxed connected reactants (parent's later request): not started.

## Changes to bundle code
- qm/common.py: step-size cap for non-TS optimisations (QM_TRUST/QM_TMAX, default 0.1/0.15); optional QM_FAST=1 grid/conv_tol.
- env .../gpu4pyscf/solvent/hessian/pcm.py: parent's `d2S_required_memory*3` patch; cutensor-cu12 installed.
- New: scan2.py (restartable scan), ts2.py (TS + freq + displaced relaxations; never run to completion), freq.py, mon.py, lastframe.py, xtb_relax.py, prof.py, go.sh, chainA.sh, chainB.sh, waitjob.sh.
- xTB used only once for restrained bad-contact relief (run/R_RC_xtbpre).

## Recommendations for a rerun
- Timing was the problem: one SCF+gradient for 75 atoms costs ~4 min on the T4 (not 1.5), and the floppy cluster needs >60 steps per minimum.
- Start from an oxyanion-hole pose and scan in <=0.15 A steps with >=25 optimisation steps per point.
