> Phase 2 (reactive pose, hydride transfer, common energy scale, NAD adduct) is in RESULTS_phase2.md.

# ALDH5A1 "S" cluster: acrolein (worker report)

Scope actually completed: **acrolein only, inherited (2W8Q SSA-aligned) pose**. Crotonaldehyde, trans-2-hexenal, the oxyanion-hole pose and hydride transfer were NOT run (GPU budget, see Failures). About 26 h of T4 time used.

## Method
- Cluster `qm/WT_xtal_S_ACR_thiolate.xyz/.json`: 56 atoms, charge 0, Cys340 thiolate / Glu306-H, N-methylnicotinamide NAD+ model, Asn205, Cys340 backbone NH, acrolein. 11 cap atoms frozen (json `frozen`).
- Geometries and frequencies: B3LYP-D3(BJ)/def2-SVP, density fitting, C-PCM eps = 4 (GPU4PySCF 1.9.3 / PySCF 2.11, geomeTRIC 1.1.1).
- Minima and scan points: GAU_LOOSE gradient criteria plus energy 1e-5 Eh and displacement 1.2e-2/2.4e-2 A. The criteria were loosened because the truncated cluster has very soft rotations that otherwise creep for 100+ steps.
- TS: geomeTRIC's TS optimiser (RS-P-RFO) refuses constraints ("Rational function optimization does not support constraints"), so it cannot be used with frozen atoms. `qm/run_ts_cart.py` was written instead: Cartesian P-RFO with Bofill update over the active atoms. It starts from the analytic Hessian of the highest scan point and converges at max|g| < 4.5e-4 and rms < 3e-4 Eh/Bohr.
- Frequencies (Hessian route): **analytic GPU4PySCF DF Hessian with C-PCM**, computed in a fresh process (`qm/run_freq.py`). It needed cuTENSOR (`cutensor-cu12`, on `LD_LIBRARY_PATH`) plus the parent's one-line low-memory patch to `gpu4pyscf/solvent/hessian/pcm.py` (`patches/`). The finite-difference fallback was never needed. Partial-Hessian analysis covers only the 45 non-frozen atoms.
- ZPE and Gvib are RRHO vibrational terms with a quasi-harmonic 100 cm-1 floor at 298.15 K. Bundle bug fixed: `nist.AMU2KG` (absent in PySCF 2.11) was changed to `nist.ATOMIC_MASS`.
- Single points: wB97X-D3BJ, M06-2X and PBE0-D3BJ with def2-TZVP and the same C-PCM, on B3LYP geometries (`qm/run_sp.py`).

## Energies (relative to RC-M, the reactant reached by relaxing the Michael TS toward reactants)
| structure | file | E(B3LYP-D3BJ/SVP) / Eh | dE | ZPE / Eh | Gvib corr / Eh | d(E+ZPE) | d(E+Gvib) | n_imag | lowest freqs / cm-1 | Hessian |
|---|---|---|---|---|---|---|---|---|---|---|
| RC-M (reactant connected to Michael TS) | ACR_14.fwd.opt.xyz | -1732.26681137 | 0.00 | 0.365694 | 0.343211 | -0.00 | 0.00 | 0 | 3, 10, 23 | analytic (GPU4PySCF) |
| TS-M (Michael TS) | ACR_14.TS.opt.xyz | -1732.26014792 | 4.18 | 0.366193 | 0.345649 | 4.49 | 5.71 | 1 | -142, 17, 25 | analytic (GPU4PySCF) |
| ENOL (enolate adduct) | ACR_14.rev.opt.xyz | -1732.26816718 | -0.85 | 0.367962 | 0.347904 | 0.57 | 2.09 | 0 | 23, 30, 33 | analytic (GPU4PySCF) |
| ADD-H (C2-protonated adduct, Glu306 carboxylate) | ACR_14H.opt.xyz | -1732.26842189 | -1.01 | 0.366774 | 0.348229 | -0.33 | 2.14 | 3 | -46, -29, -27 | analytic (GPU4PySCF) |
| RC-12 (reactant from relaxing S-C1 1.90 outward) | ACR_12_free.opt.xyz | -1732.27019966 | -2.13 | 0.365929 | 0.343851 | -1.98 | -1.72 | 0 | 11, 14, 29 | analytic (GPU4PySCF) |
| THA-c (S-C1 constrained 1.90; NOT stationary) | ACR_12.scan10.opt.xyz | -1732.25941997 | 4.64 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| RC-low (lowest reactant found; S-C3 constrained 3.73) | ACR_14.scan00.opt.xyz | -1732.27034833 | -2.22 | n/a | n/a | n/a | n/a | n/a | not computed | - |
| RC-0 (first reactant, from supplied start) | ACR_RC.opt.xyz | -1732.27003379 | -2.02 | n/a | n/a | n/a | n/a | n/a | not computed | - |


### Key distances (A)
| structure | S-C1 | S-C3 | S-C4N(NAD) | H(C1)-C4N | C1-O1 | O1-Asn205 ND2 | O1-Cys340 N |
|---|---|---|---|---|---|---|---|
| RC-M (reactant connected to Michael TS) | 4.67 | 3.19 | 4.09 | 4.10 | 1.22 | 5.49 | 5.97 |
| TS-M (Michael TS) | 4.22 | 2.37 | 4.87 | 4.18 | 1.25 | 5.16 | 4.74 |
| ENOL (enolate adduct) | 3.89 | 1.90 | 5.20 | 3.90 | 1.27 | 5.62 | 4.61 |
| ADD-H (C2-protonated adduct, Glu306 carboxylate) | 3.58 | 1.83 | 5.17 | 4.84 | 1.22 | 6.93 | 2.99 |
| RC-12 (reactant from relaxing S-C1 1.90 outward) | 3.16 | 3.74 | 4.12 | 4.56 | 1.22 | 5.15 | 3.13 |
| THA-c (S-C1 constrained 1.90; NOT stationary) | 1.90 | 3.54 | 4.55 | 4.86 | 1.32 | 5.90 | 2.66 |
| RC-low (lowest reactant found; S-C3 constrained 3.73) | 3.20 | 3.73 | 4.11 | 4.57 | 1.22 | 4.65 | 3.17 |
| RC-0 (first reactant, from supplied start) | 3.66 | 5.11 | 4.06 | 3.11 | 1.22 | 4.26 | 3.05 |


### def2-TZVP single points (dE in kcal/mol vs RC-M)
| structure | m062x/def2-tzvp / Eh | dE | pbe0-d3bj/def2-tzvp / Eh | dE | wb97x-d3bj/def2-tzvp / Eh | dE |
|---|---|---|---|---|---|---|
| RC-M (reactant connected to Michael TS) | -1733.21046663 | 0.00 | -1732.17676411 | 0.00 | -1734.28344263 | 0.00 |
| TS-M (Michael TS) | -1733.19905727 | 7.16 | -1732.17007372 | 4.20 | -1734.27019632 | 8.31 |
| ENOL (enolate adduct) | -1733.21132955 | -0.54 | -1732.18267371 | -3.71 | -1734.28570633 | -1.42 |
| ADD-H (C2-protonated adduct, Glu306 carboxylate) | -1733.21873644 | -5.19 | -1732.18887752 | -7.60 | -1734.30069492 | -10.83 |
| RC-12 (reactant from relaxing S-C1 1.90 outward) | -1733.21373474 | -2.05 | -1732.17873225 | -1.24 | -1734.28609436 | -1.66 |
| THA-c (S-C1 constrained 1.90; NOT stationary) | -1733.20906448 | 0.88 | -1732.17572064 | 0.65 | -1734.28287027 | 0.36 |
| RC-low (lowest reactant found; S-C3 constrained 3.73) | -1733.21393390 | -2.18 | -1732.17910193 | -1.47 | -1734.28649853 | -1.92 |
| RC-0 (first reactant, from supplied start) | n/a | n/a | n/a | n/a | n/a | n/a |

Michael barrier spread (electronic, vs RC-M): B3LYP/SVP 4.2, PBE0 4.2, M06-2X 7.2, wB97X-D3BJ 8.3 kcal/mol, so about 4-8 kcal/mol from functional choice alone. Measured from the lowest reactant found (RC-low, a constrained scan point 1.7-2.2 kcal/mol below RC-M with every functional), the barrier is 6.4 (B3LYP) to 10.2 (wB97X) kcal/mol. Thermal corrections add +0.3 (ZPE) to +1.5 (Gvib) kcal/mol to the barrier.

### Scans (B3LYP-D3BJ/SVP, relaxed, kcal/mol vs first point)
| S...C1 (1,2) | 3.66 | 3.41 | 3.16 | 2.91 | 2.66 | 2.51 | 2.36 | 2.21 | 2.06 | 1.91 | 1.90 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dE | 0.00 | 0.63 | -0.17 | 0.35 | 0.85 | 1.27 | 2.09 | 2.95 | 4.04 | 6.42 | 6.66 |

| S...C3 (1,4) | 3.73 | 3.33 | 2.93 | 2.53 | 2.38 | 2.23 | 2.08 | 1.93 | 1.85 |
|---|---|---|---|---|---|---|---|---|---|
| dE | 0.00 | 0.69 | 2.53 | 5.79 | 6.41 | 5.69 | 3.51 | 1.48 | 1.61 |

## Findings (computational extrapolation; model pose is not experimental)
1. **1,2-addition (inherited pose): no thiohemiacetal-oxyanion minimum.** The S...C1 scan rises monotonically to +6.7 kcal/mol at 1.90 A. Free optimisation from 1.90 A returns to a non-covalent complex (RC-12, S...C1 3.16 A), so there is no TS. The carbonyl O never enters the oxyanion hole: O...Asn205 ND2 stays 4.3-5.9 A, and only Cys340 N-H contacts it (2.7-3.1 A). This matches the parent's SSA finding (2W8Q pose; ND2...N340 5.7 A here) and is a model-deficiency signal, not an enzyme energy.
2. **Hydride transfer: not computed.** No thiohemiacetal exists in this pose to transfer from. In the reactants the aldehyde H is 3.1-4.6 A from NAD C4N.
3. **Michael (1,4) addition: validated TS.** TS-M at S...C3 2.375 A (B3LYP/SVP) is converged, has one imaginary mode of -142 cm-1, and that mode is the S-C3 stretch (largest amplitudes on C3, C2, SG). The + displacement relaxes to RC-M (S...C3 3.19 A) and the - displacement to the enolate ENOL (S...C3 1.90 A). The barrier is 4.2 kcal/mol (E), 4.5 (E+ZPE) and 5.7 (E+Gvib). ENOL is -0.9 kcal/mol (E) / +2.1 (Gvib) relative to RC-M.
4. **C2-protonated adduct.** ADD-H was made by moving the Glu306 OE2 proton onto C2 (C2...OE2 was 7.2 A in the enolate, so this is a formal proton relocation, not a modelled transfer path). It is exergonic in electronic energy by -1.0 (B3LYP), -5.2 (M06-2X), -7.6 (PBE0) and -10.8 (wB97X) kcal/mol. However, it has **3 small imaginary modes (-46, -29, -27 cm-1)**, so it is not a confirmed minimum.
5. **Inherited-pose verdict (computational, one pose):** Michael addition at C3 is kinetically accessible and gives a stable adduct, while 1,2-addition gives no covalent intermediate. This favours the 1,4 pathway in this pose and is consistent in direction with acrolein's irreversible inhibition of **rat** SSADH. That is rodent data; no human ALDH5A1 acrolein data were used. Because the pose does not use the oxyanion hole, it cannot say whether productive 1,2 chemistry outcompetes 1,4 in a properly bound pose.

## Uncertainty
- Functional spread: about 4 kcal/mol on the barrier and about 10 kcal/mol on the protonated-adduct energy.
- Conformational basin: reactant energies vary by 2.2 kcal/mol (RC-M vs RC-low, RC-12, RC-0). The Michael barrier is quoted against the connected reactant, as requested.
- Loose minimum criteria and soft modes (several 3-30 cm-1) make Gvib uncertain by roughly ±1-2 kcal/mol. ADD-H is not a stationary minimum.
- Model: NAD+ position, Glu306 rotamer and the acrolein pose are modelled, not crystallographic. There is no protein beyond the 56-atom cluster and no MD sampling, and H180Y/P182L were not examined.

## Failures / not done
- 1,2 thiohemiacetal-oxyanion minimum: does not exist in the inherited pose (relaxes back to reactants). 1,2 TS: none (scan has no interior maximum).
- Hydride transfer (inherited pose): not attempted, no thiohemiacetal start.
- Oxyanion-hole pose (parent item b) with its 1,2 and hydride steps: **not run** (budget). Its restrained pre-optimisation was queued but never executed.
- Outward-relaxed reactants (item c): done for Michael (RC-M from the TS + displacement) and 1,2 (RC-12 from S-C1 1.90 A). Not done for hydride.
- ADD-H: optimisation converged but has 3 imaginary modes (-46, -29, -27 cm-1). Re-optimisation along these modes not done.
- RC-0 (`ACR_RC`, from the supplied start): no frequencies. Attempt 1 hit a GPU OOM before cuTENSOR was installed. Attempt 2 crashed on the bundle's `nist.AMU2KG` bug after the Hessian finished, and the Hessian was lost because it was not saved before analysis (now fixed). RC-low and THA-c are constrained scan points, so no frequencies were run for them by design.
- First TS attempt via `run_opt.py --ts` (geomeTRIC) failed: RS-P-RFO with constraints is unsupported (`runs/ACR_14.TS.failed_geometric_constraints.out`).
- Crotonaldehyde and trans-2-hexenal: **not run**. `qm/build_enal.py` (extends the acrolein pose, clash check against 2W8Q + NAD, crystallographic SIN excluded) was written and tested but not used for production. `md/WT/min.pdb` is absent, so `scripts/08_place_enal.py` cannot run.

## Files
`runs/`: every `TAG.opt.xyz/.opt.json` (energies, frequencies, modes, Hessian route), `.sp.json` single points, `*.hessian.npy` (full 3N x 3N, Eh/Bohr^2), geomeTRIC trajectories `*_optim.xyz`, `.out` and PySCF logs, scan inputs `*.constraints.txt`, and `queue.log`.
`qm/`: scripts, both the bundle originals (`*.orig`) and those written or changed here: `common.py`, `run_opt.py`, `run_scan_ts.py`, `run_freq.py`, `run_ts_cart.py`, `run_sp.py`, `make_protonated_adduct.py`, `make_table.py`, `build_enal.py`, `dist.py`, `scan_vals.py`, `queue.sh`.
`patches/`: the GPU4PySCF pcm.py patch.
