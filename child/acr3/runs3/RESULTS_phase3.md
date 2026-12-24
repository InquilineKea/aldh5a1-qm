# Phase 3: crotonaldehyde versus acrolein in the ALDH5A1 S cluster

## Scope and conclusion
Crotonaldehyde (trans-2-butenal, CRO) was built by extending the existing acrolein stationary-point guesses with `qm/build_enal.py`, without new relaxed scans. The 56-atom acrolein model becomes a **59-atom** crotonaldehyde cluster. All phase-3 numerical outputs are in `runs3/`; earlier phases are retained for comparison.

**The Michael TS passes the optimization, single intended imaginary-mode, and displaced-endpoint connectivity tests.** Its product endpoint is frequency-confirmed; its reactant endpoint is optimized but has no fresh Hessian. **The hydride candidate is not a validated TS:** both refinements retain a second imaginary mode. Its negative displacement nevertheless reaches a frequency-confirmed thioester + NADH-model minimum. Its energies must not be used as established activation barriers.

The Michael energy relative to the lowest frequency-confirmed reactant is higher for crotonaldehyde than acrolein at all five tested energy levels. The enolate adduct is also less favorable. This is a modeled-cluster trend, not a prediction of human inhibition potency or turnover.

## Evidence and model provenance
- Experimental structural anchor: human ALDH5A1 C340A + SSA structure 2W8Q. Cys340 SG was restored from reduced WT 2W8O.
- Modeled elements: NAD+ nicotinamide placement was transplanted from human ALDH2 1O04 because 2W8R resolves only ADP. Glu306 uses an ALDH2 Glu268-like rotamer. The cofactor is truncated to an N-methyl-nicotinamide model; neither enal pose is experimental.
- The reactive-pose acrolein inputs were generated in phase 2 by staged restrained xTB as starting guesses, then DFT. The phase-3 chemistry calculations are DFT, not xTB.
- Rodent observations supplied by the parent: rat SSADH acrolein irreversible inhibition around 15 micromolar; crotonaldehyde and trans-2-hexenal did not inhibit at 100 micromolar in that assay; trans-2-hexenal is oxidized. These are not human ALDH5A1 kinetic data and were not independently re-reviewed here.
- No docking/pose construction is taken as evidence of turnover. Covalent-adduct formation alone does not establish irreversibility; protonation, reversal, downstream steps, accessibility, and kinetics remain unresolved.

## Methods and validation
- Closed-shell charge-zero cluster: Cys340 thiolate, Glu306 acid, NAD+ model, Asn205 and Cys340 backbone NH; 11 cap atoms frozen. The S cluster does not include a catalytic-water hydrolysis network or Cys342, and cannot assess those parts of the overarching study.
- Geometry and frequencies: B3LYP-D3BJ/def2-SVP, density fitting, C-PCM dielectric 4.0, SCF tolerance 1e-8 Eh; grids (75,302). No concurrent GPU calculations.
- Single points: B3LYP-D3BJ, PBE0-D3BJ, wB97X-D3BJ and M06-2X/def2-TZVP, same PCM, grids (99,590). All 28 SCFs converged. These are single-point sensitivities, not reoptimized geometries at each functional.
- All final frequencies used fresh-process analytic GPU4PySCF PCM Hessians with cuTENSOR and the preserved low-memory PCM patch in `patches/`. No finite-difference fallback was needed in phase 3. Full Cartesian Hessians are saved; frequency analysis retains only the 144 active Cartesian coordinates.
- ZPE and Gvib are in Eh, from positive modes only; Gvib is a 298.15 K vibrational-only correction with a 100 cm-1 quasi-harmonic floor. Imaginary modes are excluded, not converted to positive values. These are not full solution free energies.
- `n_imag` counts modes below -20 cm-1. Raw lowest four frequencies and **all** negative frequencies are shown separately, including those above that cutoff.
- Default minima use inherited GAU_LOOSE gradient criteria, energy 1e-5 Eh and displacement RMS/max 0.012/0.024 Angstrom. RC2 cleanup and constrained HT-guess relaxation use `runs3/run_min.py`: GAU gradients, energy 1e-6, displacement 0.003/0.006 Angstrom.
- TS refinement uses `runs3/run_ts_resume.py`, a checkpoint-enabled copy of `qm/run_ts_cart.py` (active Cartesian P-RFO/Bofill). Force criteria: max 4.5e-4 and RMS 3.0e-4 Eh/Bohr. An inherited/padded Hessian is only an optimizer guess, never final TS evidence. Optimizer Hessian eigenvalue counts do not replace fresh mass-weighted vibrational analysis.
- Displaced endpoint starts use +/-0.20 Angstrom maximum atomic displacement along the principal imaginary mode, then free optimization of non-frozen atoms. This tests endpoint connectivity, not a full IRC.
- PySCF prints an unspecified-eps_optical warning (default 1.78); the runs use the same default ground-state C-PCM configuration as prior phases, not a newly tuned optical solvent model. Exact code and logs are included.

## Reference and construction
Every CRO relative energy uses `runs3/CRO_RC2.opt.xyz`, the lowest frequency-confirmed CRO reactant found, at the same electronic method for each single-point comparison. No cross-stoichiometry absolute-energy subtraction is made. Acrolein uses `runs/ACR_12_free.opt.xyz`, as in the accepted phase-2 report.

The original CRO reactant optimization was not repeated: its fresh Hessian revealed a methyl instability, then a displaced cleanup produced the distinct RC2 calculation. RC2 retains the trans C1-C2-C3-C4 geometry (178.08 degrees; initial reactant 177.36 degrees). Constrained starting guesses came from acrolein RC-12, TS-M, TS-HT2, and THA-Rc respectively. Methyl rotations are starting-guess repairs, not independently sampled conformational ensembles.

## Complete phase-3 energy table
All relative energies are kcal/mol; absolute energy, ZPE and Gvib are Eh. Corrections for nonstationary or higher-order saddle points are diagnostic only.

| Structure | File in runs3 | E / Eh | dE | ZPE / Eh | Gvib / Eh | d(E+ZPE) | d(E+Gvib) |
|---|---|---|---|---|---|---|---|
| RC (reference) | CRO_RC2.opt.xyz | -1771.5728154175 | 0.00 | 0.39421894 | 0.37113727 | -0.00 | 0.00 |
| RC-original | CRO_RC.opt.xyz | -1771.5699542350 | 1.80 | 0.39356742 | 0.37181375 | 1.39 | 2.22 |
| RC-M | CRO_14.TS2m.opt.xyz | -1771.5708688759 | 1.22 | n/a | n/a | n/a | n/a |
| TS-M | CRO_14.TS2.opt.xyz | -1771.5549589987 | 11.21 | 0.39421439 | 0.37277138 | 11.20 | 12.23 |
| ENOL | CRO_14.TS2p.opt.xyz | -1771.5610685411 | 7.37 | 0.39573120 | 0.37442466 | 8.32 | 9.43 |
| RC-R | CRO_HT.TS2p.opt.xyz | -1771.5697743217 | 1.91 | n/a | n/a | n/a | n/a |
| HT candidate 1 | CRO_HT.TS.opt.xyz | -1771.5440871983 | 18.03 | 0.39016710 | 0.36984315 | 15.48 | 17.22 |
| HT candidate 2 | CRO_HT.TS2.opt.xyz | -1771.5440939127 | 18.02 | 0.39018045 | 0.36985749 | 15.49 | 17.22 |
| THIOESTER + NADH | CRO_HT.TS2m.opt.xyz | -1771.5930333637 | -12.69 | 0.39417981 | 0.37149493 | -12.71 | -12.46 |
| THA constrained | CRO_THAcR.opt.xyz | -1771.5610589543 | 7.38 | n/a | n/a | n/a | n/a |
| THA free endpoint | CRO_THA.opt.xyz | -1771.5696440330 | 1.99 | n/a | n/a | n/a | n/a |
| Michael constrained guess | CRO_14.relax.opt.xyz | -1771.5550239928 | 11.16 | 0.39414331 | 0.37265600 | 11.12 | 12.12 |
| HT constrained guess | CRO_HT.relaxR.opt.xyz | -1771.5441551629 | 17.98 | 0.39000063 | 0.36869744 | 15.34 | 16.45 |

## Frequencies and status
Negative signs denote imaginary frequencies; n/a means not calculated, not zero.

| Structure | Opt converged | n_imag < -20 | Raw lowest four / cm-1 | All negative / cm-1 | Status |
|---|---|---|---|---|---|
| RC (reference) | True | 0 | 21.8, 25.6, 26.8, 35.0 | none | Frequency-confirmed minimum |
| RC-original | True | 1 | -179.8, -9.0, 16.6, 28.4 | -179.8, -9.0 | Methyl saddle; superseded by RC2 |
| RC-M | True | n/a | n/a | n/a | Converged reactant endpoint; no Hessian |
| TS-M | True | 1 | -180.4, 27.8, 31.2, 36.8 | -180.4 | Converged, one Michael mode, both endpoints connected |
| ENOL | True | 0 | 30.5, 33.6, 37.7, 42.8 | none | Frequency-confirmed Michael adduct |
| RC-R | True | n/a | n/a | n/a | Converged reactant endpoint; no Hessian |
| HT candidate 1 | True | 2 | -850.8, -23.5, 29.4, 33.4 | -850.8, -23.5 | Two imaginary modes; not validated |
| HT candidate 2 | True | 2 | -848.8, -31.9, 28.9, 33.0 | -848.8, -31.9 | Two imaginary modes; not validated |
| THIOESTER + NADH | True | 0 | 21.7, 22.8, 38.0, 45.7 | none | Frequency-confirmed product minimum |
| THA constrained | True | n/a | n/a | n/a | S-C1 fixed at 1.95 Angstrom; not stationary |
| THA free endpoint | True | n/a | n/a | n/a | Dissociated to reactant; no Hessian |
| Michael constrained guess | True | 1 | -150.5, 22.9, 26.6, 34.8 | -150.5 | S-C3 fixed at 2.375 Angstrom; not stationary |
| HT constrained guess | False | 1 | -898.6, 13.4, 21.6, 34.2 | -898.6 | H-C4N 1.399, C1-H 1.281 Angstrom fixed; opt not converged |

## Key distances
All distances in Angstrom. All optimized outputs, including failed/nonstationary guesses, are included.

| Structure | S-C1 | S-C3 | S-C4N | H(C1)-C4N | C1-O1 | O1-Asn205 ND2 | O1-Cys340 N |
|---|---|---|---|---|---|---|---|
| RC (reference) | 3.19 | 3.74 | 4.15 | 4.56 | 1.23 | 4.83 | 3.20 |
| RC-original | 3.21 | 3.76 | 4.11 | 4.51 | 1.23 | 5.11 | 3.17 |
| RC-M | 4.39 | 3.36 | 4.14 | 3.94 | 1.22 | 5.68 | 5.95 |
| TS-M | 4.14 | 2.34 | 4.96 | 4.21 | 1.25 | 5.11 | 4.60 |
| ENOL | 3.89 | 1.91 | 5.19 | 3.93 | 1.27 | 5.61 | 4.57 |
| RC-R | 3.46 | 3.94 | 3.90 | 2.73 | 1.23 | 2.98 | 3.01 |
| HT candidate 1 | 1.96 | 3.30 | 3.66 | 1.42 | 1.26 | 4.43 | 2.68 |
| HT candidate 2 | 1.96 | 3.30 | 3.66 | 1.42 | 1.26 | 4.43 | 2.68 |
| THIOESTER + NADH | 1.81 | 3.10 | 4.82 | 1.11 | 1.22 | 4.53 | 2.80 |
| THA constrained | 1.95 | 3.71 | 4.25 | 2.40 | 1.33 | 3.04 | 2.64 |
| THA free endpoint | 3.40 | 4.08 | 3.89 | 2.73 | 1.23 | 2.96 | 3.05 |
| Michael constrained guess | 4.16 | 2.38 | 4.92 | 4.21 | 1.25 | 5.11 | 4.62 |
| HT constrained guess | 1.95 | 3.26 | 3.64 | 1.40 | 1.26 | 4.52 | 2.69 |

## Four-method def2-TZVP single points
All electronic dE values refer to RC2 at the corresponding functional. HT candidate 2 is unvalidated.

| Structure | b3lyp-d3bj E / Eh | dE | pbe0-d3bj E / Eh | dE | wb97x-d3bj E / Eh | dE | m062x E / Eh | dE |
|---|---|---|---|---|---|---|---|---|
| RC (reference) | -1773.2786023440 | 0.00 | -1771.4699786801 | 0.00 | -1773.6473452695 | 0.00 | -1772.5298546161 | 0.00 |
| RC-M | -1773.2775236740 | 0.68 | -1771.4695088129 | 0.29 | -1773.6471674177 | 0.11 | -1772.5298395305 | 0.01 |
| TS-M | -1773.2612593473 | 10.88 | -1771.4547232915 | 9.57 | -1773.6260948269 | 13.33 | -1772.5099642672 | 12.48 |
| ENOL | -1773.2674991437 | 6.97 | -1771.4653859132 | 2.88 | -1773.6399226067 | 4.66 | -1772.5202323007 | 6.04 |
| RC-R | -1773.2756472432 | 1.85 | -1771.4678546450 | 1.33 | -1773.6413567313 | 3.76 | -1772.5232236572 | 4.16 |
| HT candidate 2 | -1773.2475303207 | 19.50 | -1771.4469444155 | 14.45 | -1773.6116004954 | 22.43 | -1772.4931254336 | 23.05 |
| THIOESTER + NADH | -1773.2961208624 | -10.99 | -1771.4949569297 | -15.67 | -1773.6751587200 | -17.45 | -1772.5532047117 | -14.65 |

## Side-by-side acrolein / crotonaldehyde
Each substrate uses its own lowest frequency-confirmed reactant. ACR hydride TS was validated in phase 2; CRO hydride entries are only candidate energies. The ACR thioester retains -30/-25 cm-1 modes, while the CRO thioester is frequency-confirmed.

| State | Method | ACR dE | CRO dE | CRO minus ACR |
|---|---|---|---|---|
| Michael TS | B3LYP-D3BJ/SVP | 6.31 | 11.21 | 4.90 |
| Michael TS | b3lyp-d3bj/TZVP | 6.59 | 10.88 | 4.30 |
| Michael TS | pbe0-d3bj/TZVP | 5.43 | 9.57 | 4.14 |
| Michael TS | wb97x-d3bj/TZVP | 9.98 | 13.33 | 3.36 |
| Michael TS | m062x/TZVP | 9.21 | 12.48 | 3.27 |
| Enolate adduct | B3LYP-D3BJ/SVP | 1.28 | 7.37 | 6.10 |
| Enolate adduct | b3lyp-d3bj/TZVP | 1.85 | 6.97 | 5.11 |
| Enolate adduct | pbe0-d3bj/TZVP | -2.47 | 2.88 | 5.36 |
| Enolate adduct | wb97x-d3bj/TZVP | 0.24 | 4.66 | 4.41 |
| Enolate adduct | m062x/TZVP | 1.51 | 6.04 | 4.53 |
| Hydride TS / unvalidated candidate | B3LYP-D3BJ/SVP | 14.51 | 18.02 | 3.51 |
| Hydride TS / unvalidated candidate | b3lyp-d3bj/TZVP | 16.88 | 19.50 | 2.62 |
| Hydride TS / unvalidated candidate | pbe0-d3bj/TZVP | 11.65 | 14.45 | 2.81 |
| Hydride TS / unvalidated candidate | wb97x-d3bj/TZVP | 19.72 | 22.43 | 2.71 |
| Hydride TS / unvalidated candidate | m062x/TZVP | 20.61 | 23.05 | 2.44 |
| Thioester + NADH | B3LYP-D3BJ/SVP | -13.26 | -12.69 | 0.57 |
| Thioester + NADH | b3lyp-d3bj/TZVP | -10.98 | -10.99 | -0.02 |
| Thioester + NADH | pbe0-d3bj/TZVP | -15.54 | -15.67 | -0.14 |
| Thioester + NADH | wb97x-d3bj/TZVP | -17.79 | -17.45 | 0.34 |
| Thioester + NADH | m062x/TZVP | -14.82 | -14.65 | 0.17 |

The constrained 1.95 Angstrom thiohemiacetal is +2.78 kcal/mol for ACR versus +7.38 for CRO relative to each global reference at B3LYP/SVP; both free optimizations return to reactant-like geometries. This does **not** prove a zero attack barrier or exclude all thiohemiacetal conformers: no stable intermediate or separate attack TS was located along these attempted geometries.

## Endpoint and pathway findings

1. **Michael:** TS-M is +11.21 kcal/mol globally and +9.98 from its connected RC-M. Its sole imaginary mode is -180.4 cm-1, dominated by C3/SG Michael bond motion. Positive displacement reaches ENOL (S-C3 1.91 Angstrom); negative displacement reaches RC-M (3.36 Angstrom). ENOL is a local minimum at +7.37 globally, not a thermodynamic sink. The RC-M endpoint has no Hessian, so its strict minimum character remains unconfirmed even though its free optimization converged.
2. **Hydride:** candidate 2 is +18.02 kcal/mol globally, or +16.11 from connected RC-R. The -848.8 cm-1 mode is aldehyde-H/NAD-C4N transfer; the -31.9 cm-1 mode is predominantly Glu306 carboxyl/OH motion. It fails the one-imaginary-mode rule. Positive displacement reaches RC-R (S-C1 3.46, H-C4N 2.73 Angstrom); negative displacement reaches thioester + NADH (S-C1 1.81, H-C4N 1.11). Both optimize; only the product has a fresh endpoint Hessian. This is consistent with coupled S-C1 formation/hydride transfer but is not a validated reaction path or rate barrier.
3. **Thioester:** -12.69 kcal/mol at B3LYP/SVP; no negative modes in the partial Hessian. The model product is N-methyl-dihydronicotinamide plus acyl enzyme, not the full native cofactor complex. Hydrolysis and product release were not computed.
4. **Thiohemiacetal:** constrained S-C1 1.95 Angstrom structure has O...ND2 3.04 and O...N340 2.64 Angstrom. Releasing only that reactive restraint (caps remain frozen) gives S-C1 3.40 and C1-O1 1.23 Angstrom. The covalent intermediate does not persist in this attempt. The final reactant-like geometry is +1.99 globally and lacks a frequency calculation.
5. **NAD side addition:** no optimized CRO structure forms an S-C4N bond; distances in the complete table remain at least 3.64 Angstrom. A separate CRO NAD-adduct search was not part of this phase; its barrier or absence cannot be inferred.

## Failures, interrupted calculations and omitted work
| Calculation / artifact | Outcome / treatment |
|---|---|
| Original CRO_RC optimization | Finished before suspension; retained without reoptimization. Fresh frequencies show -179.8 and -9.0 cm-1. Distinct displaced cleanup RC2 is frequency-confirmed. |
| CRO_14.TS initial search | Interrupted by usage-limit suspension. Original output/trajectory preserved as suspended files; restarted from the saved last geometry, not from a completed result. |
| CRO_14.TS resume | Inherited padded Hessian lost the intended negative coordinate (followed eigenvalue became positive); stopped nonconverged. Checkpoint, output and trajectory retained. |
| CRO_14.repair | A 60-degree methyl-rotation constrained repair rose into an unfavorable basin; stopped after 17 steps. No final stationary point, energy comparison or Hessian is assigned. |
| CRO_14.relax | Constrained starting guess, not a TS despite its negative mode. Fresh Hessian enabled distinct successful CRO_14.TS2 search. |
| CRO_HT.relaxR | Hit 30-step cap, converged=false; H-C4N and C1-H were fixed. Its frequency analysis was an optimizer seed, not stationary-point validation. S-C1 was NOT constrained in this job. |
| CRO_HT.TS | Geometry converged but fresh Hessian gave -850.8/-23.5 cm-1. Rejected as validated TS. |
| aborted_HT_TSp/ | Endpoint optimization from first HT candidate was stopped when the extra imaginary mode was addressed. Starts and logs retained; not treated as an endpoint result. |
| CRO_HT.TS2 | Cleanup along the second mode did not remove it: -848.8/-31.9 cm-1. No third cleanup within the cap. Both endpoint relaxations completed but do not cure the saddle-order failure. |
| RC-M, RC-R, THA-free endpoint | Optimizations converged, fresh Hessians not calculated. Not frequency-confirmed minima. |
| THA constrained | Artificial 1.95 Angstrom distance; not stationary. Free optimization dissociates. No standalone attack TS established. |
| CRO C2-protonated Michael adduct | Optional, omitted at budget cap. No proton-transfer path or irreversible-inhibition claim. |
| Further HT cleanup, RC endpoint Hessians, THA constrained single points | Not run within budget. Main RC, both TS geometries, both products and connected RCs have all four requested single points. |
| trans-2-Hexenal, HNE/SSA, mutant environments, QM-size sensitivity, Cys342 redox, hydrolysis | Outside this final worker phase; not investigated here. |

Historical failures in phases 1/2 remain documented in the unchanged earlier reports; they were not repeated. The bundled queue JSON files include superseded plans: do not blindly run every queue; consult `job_state.json` and this report.

## Uncertainty and interpretation
- CRO Michael energies span 9.57-13.33 kcal/mol across the four TZVP methods. The corresponding unvalidated hydride candidate spans 14.45-23.05. These functional ranges are sensitivities, not statistical confidence intervals; the hydride range is not a validated barrier range.
- CRO minus ACR Michael shifts are +4.90 kcal/mol at B3LYP/SVP and +3.27 to +4.30 at TZVP. The direction is consistent in this cluster. A validated hydride competition ratio cannot be calculated because the CRO hydride saddle is unconfirmed.
- CRO reactant conformers differ by about 1.2-2.0 kcal/mol at B3LYP/SVP and up to 4.16 at TZVP. Connected-reactant references are provided separately; global-reference barriers implicitly assume accessible equilibration between poses, which was not tested.
- Partial-Hessian vibrational corrections shift the Michael value by +1.02 kcal/mol and the hydride candidate by -0.80. There is no calibrated error bound for omitted protein/environment/conformational entropy. Soft-mode/frozen-boundary and anharmonic errors can be kcal/mol scale; reporting two decimals is numerical bookkeeping, not physical precision.
- No QM-region-size, explicit-protein electrostatic, dielectric, or configurational-ensemble sensitivity was run in this phase. These unquantified model uncertainties may exceed the electronic-method spread. No prediction of mutant H180Y/P182L behavior follows.
- The Michael structures lack the canonical Asn205 carbonyl contact; the hydride candidate also moves O away from Asn205. Both inherit a small, truncated, modeled active-site environment. The comparison does not establish full-enzyme pathway selectivity.
- No experimentally established human CRO oxidation or inhibition result is supplied by these calculations. The model trend is compatible with reduced Michael reactivity relative to acrolein, but does not explain or reproduce the rodent assay quantitatively.

## Runtime, integrity and reproducibility
Sequential job-state wall time is 18.34 hours, plus approximately 2 hours reserved/accounted for the initial CRO optimizations, original RC Hessian and interrupted work outside that ledger: approximately 20.34 hours total. The original allowance was approximately 20 hours; no optional new GPU work was started after the final product Hessian. This is an approximate process-wall accounting, not GPU hardware-utilization metering, and suspension time is excluded.

SHA-256 audit verified **644 earlier files** in `runs/` and `runs2/`: zero changed, missing or added files. See `earlier_files_audit.json` and the original manifest. No earlier result or script was rewritten by report generation. All phase-3 outputs, unsuccessful starts, trajectories, checkpoints, Hessians, JSON metadata and logs are retained.

The final archive contains the unchanged previous phases and their reports for comparison, `runs3/`, `qm/`, structure-building prerequisites, environment recipe and PCM patch. `RESULTS_phase3.md` is also placed at the archive root. Run scripts from the extracted bundle root. Machine-readable records are in `runs3/phase3_records.json`; full original frequencies remain in each `.opt.json`. `runs3/requirements_phase3.txt` records the installed environment. The archive excludes virtual environments, bytecode caches and itself.
