# Cys340-Cys342 redox switch of human ALDH5A1: DFT cluster models

All numbers here are computed on a 33-41 atom loop model. They are model energies, not measured redox potentials, pKa values or rate constants.

## 1. What is experimental and what is computed

- **Experimental anchors (human enzyme):** heavy-atom positions of the Cys340-Val341-Cys342 loop in crystal structure 2W8N (oxidised, Cys340-Cys342 disulfide) and 2W8O (reduced, dithiol). Inputs: `qm/redox/loop_2W8N.xyz/.json`, `qm/redox/loop_2W8O.xyz/.json`, built by `scripts/09_redox_loop.py`.
- **Computed, not experimental:** all hydrogens, every optimised geometry, the cross-frame states (dithiol in the 2W8N frame, disulfide forced into the 2W8O frame), thiolates, sulfenic acids, CH3S-S mixed disulfides, explicit waters, scan points, the transition state and its end points.
- No rodent data are used in this part. No sulfenic acid or mixed disulfide of ALDH5A1 Cys340/Cys342 has been structurally observed in the two anchors; those states are computational extrapolation.

## 2. Model and level

- Model: Cys340, Val341 truncated to Gly-like backbone, Cys342, with N/C caps. Frozen atoms: cap atoms and the CA atoms (8 atoms; list in each json, key `frozen`). `R*` models release the CA atoms and keep only the caps frozen.
- Geometry and frequencies: B3LYP-D3BJ/def2-SVP, C-PCM eps 4.0, density fitting, grid (75,302), GPU4PySCF. Frequencies from the analytic Hessian in a fresh process, projected to the non-frozen atoms (partial Hessian). `Gvib corr` is the vibrational (harmonic, 298 K) free-energy correction including ZPE; no translational/rotational terms are in it.
- Single points on those geometries: B3LYP-D3BJ, PBE0-D3BJ, wB97X-D3BJ and M06-2X(-D3zero) with def2-TZVPD at eps 4.0; B3LYP-D3BJ/def2-SVP and /def2-TZVPD at eps 78.4. def2-TZVPD worked for every structure, so no def2-TZVP fallback was needed. The eps 78.4 repeat was done for B3LYP only (approved trim).
- **Anions need the diffuse TZ numbers.** Every reaction that changes the number or size of anions (thiolate, CH3S-, OH-) moves by 5-40 kcal/mol between def2-SVP and def2-TZVPD (see 2b and 4 below). For those rows use the TZVPD columns; the SVP column is only the optimisation level.
- Transition-state optimisation: own partitioned-RFO optimiser in the Cartesians of the non-frozen atoms (`redox/prfo.py`), because geomeTRIC cannot do TS searches with frozen atoms.

## 3. Item 1: conformational strain of the switch

Geometries (A, degrees), B3LYP-D3BJ/def2-SVP/eps 4:

| model | meaning | S-S | CA-CA | CB-CB | C-S (340, 342) | C-S-S-C |
|---|---|---|---|---|---|---|
| N_SS | disulfide, 2W8N frame | 2.09 | 5.10 | 3.79 | 1.83, 1.85 | 80 |
| O_SS | disulfide forced into 2W8O frame (staged S-S restraint, released) | 2.23 | 5.36 | 4.97 | 1.99, 2.00 | 113 |
| RN_SS | disulfide, 2W8N start, CA released | 2.09 | 5.04 | 3.78 | 1.83, 1.85 | 72 |
| RO_SS | disulfide, 2W8O start, CA released | 2.09 | 4.07 | 3.98 | 1.87, 1.85 | 90 |
| N_SH | dithiol in 2W8N frame (2 H added) | 3.97 | 5.10 | 3.98 | 1.82, 1.84 | - |
| O_SH | dithiol, 2W8O frame | 9.58 | 5.36 | 6.89 | 1.83, 1.83 | - |
| RO_SH | dithiol, 2W8O start, CA released | 9.95 | 5.80 | 7.26 | 1.83, 1.83 | - |

Energies are the "1 ..." rows of the reaction table (section 8).

- The oxidised (2W8N) frame hosts the dithiol at +2 to +4 kcal/mol (all methods) relative to the dithiol in its own 2W8O frame.
- The reduced (2W8O) frame cannot host a disulfide: +100 to +113 kcal/mol with the CA atoms frozen, with both C-S bonds stretched to 2.0 A. This is a rigid-frame number, not a physical free energy; it says the backbone must rearrange before or while the disulfide forms.
- With CA released the 2W8O-derived disulfide is still 22-27 kcal/mol above the 2W8N-derived one and its CA-CA collapses to 4.07 A, i.e. the caps alone still hold the loop in a conformation that disfavours the disulfide.
- Not done: CA-released dithiol from the 2W8N start (dropped for time).
- RO_SH has one very soft mode at -9 cm-1 that the frequency code does not count as imaginary (below its threshold); treat it as a minimum on a flat surface, and its Gvib as uncertain by about 1 kcal/mol.
- Vibrational corrections are not compared between models with different frozen sets (frozen and CA-released).

## 4. Item 4: protonation states

Geometries: N_S340m S-S 3.33 A, N_S342m 4.31 A (2W8N frame); O_S340m 9.50 A, O_S342m 9.80 A (2W8O frame).

Deprotonation relative to CH3SH/CH3S- ("4 ..." rows; negative = the loop thiol is more acidic than CH3SH in this model). B3LYP-D3BJ/def2-TZVPD, kcal/mol:

| site, frame | eps 4 | eps 78.4 | spread of 4 functionals, eps 4 |
|---|---|---|---|
| Cys340, 2W8N frame | -4.9 | -0.9 | -4.9 to -6.9 |
| Cys342, 2W8N frame | -7.5 | -3.2 | -7.5 to -9.1 |
| Cys340, 2W8O frame | -9.8 | -2.7 | -9.5 to -10.6 |
| Cys342, 2W8O frame | -0.6 | +0.9 | -0.6 to -1.4 |

- In the reduced (2W8O) frame the Cys340 thiolate is favoured over the Cys342 thiolate by 9 kcal/mol at eps 4 and 3.6 kcal/mol at eps 78.4; in the oxidised frame the order is reversed by 2-3 kcal/mol.
- These differences come from intramolecular N-H...S contacts within a three-residue model and shrink strongly with the dielectric constant. They do not include Glu306, the oxyanion hole, NAD+ or any protein field, so they are not pKa predictions.

## 5. Item 2: redox thermodynamics

All rows are balanced; small molecules were computed separately at the same level. Separate-fragment energies carry large errors: C-PCM solvation of OH- and CH3S- (tens of kcal/mol uncertainty for OH-), no translational/rotational entropy, no explicit hydrogen bonds. Only trends are meaningful.

- **2a, dithiol + H2O2 -> disulfide + 2 H2O:** -71 to -78 kcal/mol (TZVPD, four functionals, three frame choices); 13 kcal/mol less negative with def2-SVP. Strongly downhill in every variant, as expected for peroxide oxidation of a dithiol.
- **2b step 1, sulfenic acid formation:** from the neutral thiol, -54 to -56 (Cys340) and -56 to -59 (Cys342) kcal/mol. From the thiolate with free OH- as product, -24 to -28 at eps 4 and about -36 at eps 78.4 (TZVPD); the def2-SVP value (+7 to +9) is wrong in sign because OH- is badly described without diffuse functions.
- **2b step 2, sulfenic acid + neighbouring thiol -> disulfide + H2O:** -22 to -23 (Cys340-SOH) and -19 to -21 (Cys342-SOH) kcal/mol. With the thiolate and free OH- as product: +6 to +13 at eps 4, about -2 at eps 78.4; that sign depends entirely on OH- solvation.
- With the leaving hydroxide kept in the model and hydrogen-bonded by two explicit waters (SOH340w2_R -> SOH340w2_P, same atoms on both sides, so no separate-fragment error): -2 to -8 kcal/mol at TZVPD (-10 at SVP). The 6 kcal/mol functional spread is the method uncertainty for this step.
- The Cys342 sulfenic acid is 2.3-2.9 kcal/mol more stable than the Cys340 sulfenic acid (neutral, TZVPD); the model does not favour one assignment strongly.
- **2c, disulfide + 2 CH3SH -> dithiol + CH3SSCH3:** -2 to -4 kcal/mol in the 2W8N frame, -5 to -7 with each state in its own frame. The loop disulfide is slightly less stable than CH3SSCH3 in this model; within the method and entropy error this is close to thermoneutral.
- **2c stepwise with CH3S-:** step 1 gives the Cys340-SSCH3 mixed disulfide + Cys342 thiolate at -11 to -14 (eps 4) and -6 (eps 78.4); the Cys342-SSCH3 product is -2 to -6 (eps 4) and +1 (eps 78.4). Step 2 (second CH3SH, releasing CH3SSCH3) is +1 from the Cys340 mixed disulfide and -1 to -7 from the Cys342 one.
- Caution on the Cys342-SSCH3 "product" (N_SSMe342_S340m): the optimised structure is not a clean mixed disulfide. The Cys340 thiolate sits 2.79 A from SG342 and the new S-S bond is long (2.26 A), a three-centre [S...S-S]- adduct. The same holds for the Cys342-SOH/Cys340-thiolate minimum (S...S 2.80 A). In the 2W8N frame the Cys340 thiolate cannot move away from SG342.
- Not computed: neutral mixed disulfides (other Cys as thiol).

## 6. Item 3: transition states

### 6.1 Cys342-S- + Cys340-S-OH -> disulfide + OH-, two explicit waters: TS found

- TS_SOH340w2b.TS: converged stationary point, exactly one imaginary mode (-71 cm-1). S...S 3.50 A, S-O 1.73 A (1.71 A in the reactant). The mode is dominated by the S...S approach (derivative of the S...S distance along the normalised mode -0.82) with a small S-O stretch component (+0.16).
- Displaced both ways along the mode and relaxed: `.rev` (S...S 4.28 A, S-O 1.71 A, sulfenic acid + thiolate, 0 imaginary) and `.fwd` (S-S 2.18 A, S...O 2.45 A, disulfide + hydroxide held by the waters, 0 imaginary). Both are converged minima.
- Barrier from the `.rev` minimum: 1.2 (SVP), 1.3-2.3 (four functionals, TZVPD), 2.3 (B3LYP/TZVPD eps 78.4) kcal/mol electronic; 1.4 with the vibrational correction at SVP. Reaction energy rev -> fwd: -5 to -10 kcal/mol.
- Interpretation limits: this is a very early, very low TS on a flat surface. It is the approach of the thiolate, with S-O cleavage following downhill without a second barrier in this model. A 1-2 kcal/mol barrier is below the method error, so the supportable statement is "no significant intrinsic barrier once Cys342 is a thiolate next to Cys340-SOH in the 2W8N-type loop conformation with the hydroxide solvated". The model contains nothing about how the loop reaches that conformation from the 2W8O frame (section 3), or about forming the thiolate; those are likely the costly parts and are not computed here.
- Same geometry as the scan maximum: the P-RFO optimiser accepted the 3.50 A scan point at step 0 (max gradient 2.7e-4 Eh/bohr). It qualifies as a TS through the Hessian (one negative eigenvalue) and the two-sided relaxation, not through the scan.
- The one-water variant was not attempted (trimmed plan).
- First attempt (TS_SOH340w2, coarser scan): failed, see section 9.

### 6.2 CH3S- attack at SG340 of the disulfide: no TS

- Relaxed scan S(Me)...SG340 3.0 -> 2.2 A is monotonically downhill by 6.6 kcal/mol; no interior maximum, so no TS optimisation was run and no TS is claimed. The 2.7 A scan point did not converge (60-step limit).
- Releasing the scan end points gave the same minimum twice (Me340_R and Me340_P: S(Me)-SG340 2.18 A, SG340...SG342 3.00 A, energies equal within 0.1 kcal/mol): a three-centre [CH3S-S...S]- adduct, 2-8 kcal/mol above the fully separated Cys340-SSCH3 / Cys342-thiolate minimum N_SSMe340_S342m (S...S 4.49 A) depending on functional.
- Supportable statement: in this model CH3S- adds to SG340 without an electronic barrier from 3.0 A. No barrier height is reported.

### 6.3 CH3S- attack at SG342 of the disulfide: no TS

- The in-line backside position at SG342 is blocked by the Cys342 carbonyl O, so the start was an off-axis placement. Relaxed scan S(Me)...SG342 3.0 -> 2.2 A is monotonically downhill by 5.7 kcal/mol (all points converged); SG340-SG342 lengthens from 2.24 to 2.88 A. No interior maximum, no TS optimisation, no TS claimed. End points were not released.

### 6.4 Reverse assignment, Cys340-S- + Cys342-S-OH, two waters: no TS

- Relaxed S...S scan 3.3 -> 2.2 A is monotonically downhill by 12.0 kcal/mol (all points converged); S-O lengthens from 1.76 to 2.21 A at S...S 2.35 A. No interior maximum, no TS optimisation, no TS claimed.
- The Cys340 thiolate is held 2.8 A from SG342 by the 2W8N frame even without waters, so this model starts inside any approach barrier; larger separations were not probed.

### 6.5 Summary of TS searches

| step | result |
|---|---|
| Cys342-S- + Cys340-SOH, 2 waters | TS found (1 imaginary mode, both end points minima), barrier 1-2 kcal/mol |
| same, first attempt with coarser scan | failed (unconverged, 2 negative eigenvalues, rejected) |
| same, 1 water | not attempted |
| Cys340-S- + Cys342-SOH, 2 waters | no TS: scan downhill |
| CH3S- at SG340 | no TS: scan downhill |
| CH3S- at SG342 | no TS: scan downhill (off-axis approach only) |

All four substitution steps at sulfur are barrierless or nearly so in this gas-like continuum model once the anionic nucleophile is within 3-3.5 A. Thiolate formation, desolvation and loop rearrangement, which are not in the model, are therefore the candidates for the rate-limiting part; that is an inference, not a computed result.

## 7. Stationary points: energies (Eh), frequencies

E, ZPE and Gvib at B3LYP-D3BJ/def2-SVP/C-PCM eps 4. TS_SOH340w2.TS is the rejected, unconverged point of the first attempt (kept for the record, not a stationary point). Scan points and staging geometries are constrained structures without frequencies and are not listed (files `*.scan*`, `O_SS.pull*`).

| tag | charge | E(B3LYP-D3BJ/SVP, eps 4) | ZPE | Gvib corr | nimag | lowest cm-1 | converged |
|---|---|---|---|---|---|---|---|
| Me340_P | -1 | -2105.056764 | 0.23432 | 0.22000 | 0 | 39 | True |
| Me340_R | -1 | -2105.056674 | 0.23435 | 0.22004 | 0 | 38 | True |
| N_S340m | -1 | -1667.672790 | 0.20443 | 0.19354 | 0 | 62 | True |
| N_S342m | -1 | -1667.676997 | 0.20423 | 0.19307 | 0 | 65 | True |
| N_SH | 0 | -1668.181201 | 0.21365 | 0.20163 | 0 | 60 | True |
| N_SOH340 | 0 | -1743.320695 | 0.21928 | 0.20625 | 0 | 57 | True |
| N_SOH340_S342m | -1 | -1742.818749 | 0.20968 | 0.19748 | 0 | 50 | True |
| N_SOH342 | 0 | -1743.328014 | 0.22009 | 0.20761 | 0 | 27 | True |
| N_SOH342_S340m | -1 | -1742.827771 | 0.21010 | 0.19851 | 0 | 46 | True |
| N_SS | 0 | -1666.982734 | 0.19716 | 0.18748 | 0 | 62 | True |
| N_SSMe340_S342m | -1 | -2105.059712 | 0.23483 | 0.22068 | 0 | 46 | True |
| N_SSMe342_S340m | -1 | -2105.059106 | 0.23491 | 0.22075 | 0 | 53 | True |
| O_S340m | -1 | -1667.683086 | 0.20374 | 0.19245 | 0 | 59 | True |
| O_S342m | -1 | -1667.664385 | 0.20430 | 0.19277 | 0 | 53 | True |
| O_SH | 0 | -1668.184120 | 0.21377 | 0.20185 | 0 | 59 | True |
| O_SS | 0 | -1666.821327 | 0.19509 | 0.18551 | 0 | 67 | True |
| RN_SS | 0 | -1666.985025 | 0.22386 | 0.21018 | 0 | 28 | True |
| RO_SH | 0 | -1668.192598 | 0.24064 | 0.22585 | 0 | -9 | True |
| RO_SS | 0 | -1666.942961 | 0.22424 | 0.21073 | 0 | 24 | True |
| SOH340w2_P | -1 | -1895.609443 | 0.25965 | 0.24373 | 0 | 32 | True |
| SOH340w2_R | -1 | -1895.593529 | 0.25999 | 0.24316 | 0 | 27 | True |
| TS_SOH340w2.TS | -1 | -1895.600209 | 0.25948 | 0.24364 | 1 | -36 | False |
| TS_SOH340w2b.TS | -1 | -1895.591683 | 0.25975 | 0.24350 | 1 | -71 | True |
| TS_SOH340w2b.fwd | -1 | -1895.609800 | 0.25911 | 0.24297 | 0 | 28 | True |
| TS_SOH340w2b.rev | -1 | -1895.593526 | 0.26000 | 0.24317 | 0 | 27 | True |
| small/CH3SH | 0 | -438.570271 | 0.04564 | 0.04523 | 0 | 250 | True |
| small/CH3SSCH3 | 0 | -875.950008 | 0.07669 | 0.07377 | 0 | 104 | True |
| small/CH3Sm | -1 | -438.044512 | 0.03556 | 0.03550 | 0 | 696 | True |
| small/H2O | 0 | -76.365809 | 0.02112 | 0.02112 | 0 | 1626 | True |
| small/H2O2 | 0 | -151.432413 | 0.02629 | 0.02609 | 0 | 345 | True |
| small/OHm | -1 | -75.770827 | 0.00801 | 0.00801 | 0 | 3518 | True |

Single-point energies (Eh) on the same geometries, C-PCM eps 4 unless marked e78 (eps 78.4):

| tag | B3LYP/TZVPD | PBE0/TZVPD | wB97X/TZVPD | M06-2X/TZVPD | B3LYP/SVP e78 | B3LYP/TZVPD e78 |
|---|---|---|---|---|---|---|
| Me340_P | -2106.526029 | -2104.994534 | -2106.747588 | -2105.977604 | -2105.085223 | -2106.556247 |
| Me340_R | -2106.526020 | -2104.994616 | -2106.747768 | -2105.977706 | -2105.085059 | -2106.556171 |
| N_S340m | -1668.959522 | -1667.636302 | -1669.176768 | -1668.478398 | -1667.702792 | -1668.990624 |
| N_S342m | -1668.963693 | -1667.641001 | -1669.181095 | -1668.481880 | -1667.706044 | -1668.994167 |
| N_SH | -1669.454919 | -1668.130558 | -1669.674049 | -1668.965530 | -1668.192140 | -1669.467296 |
| N_SOH340 | -1744.696646 | -1743.294902 | -1744.923141 | -1744.180163 | -1743.333815 | -1744.711190 |
| N_SOH340_S342m | -1744.206814 | -1742.806587 | -1744.431587 | -1743.697912 | -1742.849117 | -1744.238704 |
| N_SOH342 | -1744.700426 | -1743.298467 | -1744.926805 | -1744.184723 | -1743.339511 | -1744.713341 |
| N_SOH342_S340m | -1744.210430 | -1742.808797 | -1744.431257 | -1743.698424 | -1742.855559 | -1744.239401 |
| N_SS | -1668.258367 | -1666.943518 | -1668.475109 | -1667.778990 | -1666.993699 | -1668.270649 |
| N_SSMe340_S342m | -2106.533364 | -2105.003223 | -2106.759898 | -2105.988724 | -2105.088989 | -2106.564229 |
| N_SSMe342_S340m | -2106.525196 | -2104.992630 | -2106.743241 | -2105.974950 | -2105.085625 | -2106.552759 |
| O_S340m | -1668.971813 | -1667.649122 | -1669.188398 | -1668.489118 | -1667.708452 | -1668.998124 |
| O_S342m | -1668.957137 | -1667.633851 | -1669.174771 | -1668.475410 | -1667.698881 | -1668.992443 |
| O_SH | -1669.459368 | -1668.135431 | -1669.679079 | -1668.971420 | -1668.195306 | -1669.472067 |
| O_SS | -1668.088923 | -1666.771552 | -1668.294341 | -1667.605580 | -1666.834077 | -1668.102929 |
| RN_SS | -1668.260173 | -1666.945627 | -1668.476226 | -1667.780381 | -1666.995078 | -1668.271588 |
| RO_SH | -1669.465449 | -1668.141547 | -1669.684579 | -1668.976841 | -1668.202889 | -1669.477127 |
| RO_SS | -1668.215296 | -1666.900847 | -1668.432271 | -1667.737038 | -1666.959094 | -1668.232963 |
| SOH340w2_P | -1897.187686 | -1895.611871 | -1897.423011 | -1896.592466 | -1895.638499 | -1897.218080 |
| SOH340w2_R | -1897.174388 | -1895.601161 | -1897.417272 | -1896.589138 | -1895.624084 | -1897.206736 |
| TS_SOH340w2.TS | missing | missing | missing | missing | missing | missing |
| TS_SOH340w2b.TS | -1897.171360 | -1895.597642 | -1897.413638 | -1896.587086 | -1895.621565 | -1897.203026 |
| TS_SOH340w2b.fwd | -1897.190979 | -1895.615202 | -1897.428731 | -1896.597803 | -1895.640513 | -1897.222867 |
| TS_SOH340w2b.rev | -1897.174394 | -1895.601168 | -1897.417273 | -1896.589134 | -1895.624068 | -1897.206730 |
| small/CH3SH | -438.760343 | -438.542672 | -438.771292 | -438.686463 | -438.571416 | -438.761614 |
| small/CH3SSCH3 | -876.328211 | -875.903358 | -876.348541 | -876.191892 | -875.951440 | -876.329820 |
| small/CH3Sm | -438.257123 | -438.039545 | -438.265492 | -438.188288 | -438.071844 | -438.283447 |
| small/H2O | -76.474441 | -76.388206 | -76.484920 | -76.436333 | -76.368239 | -76.477073 |
| small/H2O2 | -151.630426 | -151.466338 | -151.648695 | -151.561758 | -151.435255 | -151.633347 |
| small/OHm | -75.938438 | -75.847403 | -75.945039 | -75.898197 | -75.805515 | -75.971106 |

## 8. Reaction energies (kcal/mol, products minus reactants, electronic unless marked)

| reaction | B3LYP/SVP | B3LYP/TZVPD | PBE0/TZVPD | wB97X/TZVPD | M06-2X/TZVPD | B3LYP/SVP e78 | B3LYP/TZVPD e78 | B3LYP/SVP E+Gvib |
|---|---|---|---|---|---|---|---|---|
| 1 strain: disulfide 2W8O frame vs 2W8N frame | 101.3 | 106.3 | 107.9 | 113.4 | 108.8 | 100.2 | 105.2 | 100.0 |
| 1 strain: dithiol 2W8N frame vs 2W8O frame | 1.8 | 2.8 | 3.1 | 3.2 | 3.7 | 2.0 | 3.0 | 1.7 |
| 1 CA released: disulfide (2W8N start) vs frozen | -1.4 | -1.1 | -1.3 | -0.7 | -0.9 | -0.9 | -0.6 | n/a (different frozen sets) |
| 1 CA released: disulfide (2W8O start) vs 2W8N frozen | 25.0 | 27.0 | 26.8 | 26.9 | 26.3 | 21.7 | 23.6 | n/a (different frozen sets) |
| 1 CA released: dithiol (2W8O start) vs frozen | -5.3 | -3.8 | -3.8 | -3.5 | -3.4 | -4.8 | -3.2 | n/a (different frozen sets) |
| 2a dithiol + H2O2 -> disulfide + 2 H2O (2W8N frame) | -63.2 | -76.5 | -77.2 | -76.7 | -78.0 | -64.5 | -77.9 | -62.0 |
| 2a same, each state in its own crystal frame (O_SH -> N_SS) | -61.4 | -73.7 | -74.1 | -73.5 | -74.3 | -62.5 | -74.9 | -60.3 |
| 2a same, CA-released references (RO_SH -> RN_SS) | -57.5 | -71.0 | -71.6 | -70.8 | -71.8 | -58.6 | -72.3 | -57.2 |
| 2b1 Cys340-S- + H2O2 -> Cys340-SOH + OH- | 8.6 | -28.3 | -24.9 | -26.8 | -24.0 | -0.8 | -36.6 | 5.2 |
| 2b1 Cys340-SH + H2O2 -> Cys340-SOH + H2O | -45.7 | -53.8 | -54.1 | -53.5 | -56.0 | -46.8 | -55.0 | -46.0 |
| 2b1' Cys342-S- + H2O2 -> Cys342-SOH + OH- | 6.6 | -28.1 | -24.2 | -26.4 | -24.6 | -2.3 | -35.7 | 4.4 |
| 2b1' Cys342-SH + H2O2 -> Cys342-SOH + H2O | -50.3 | -56.2 | -56.3 | -55.8 | -58.8 | -50.4 | -56.3 | -49.7 |
| 2b2 Cys340-SOH/Cys342-SH -> disulfide + H2O | -17.5 | -22.7 | -23.1 | -23.1 | -22.1 | -17.6 | -22.9 | -16.0 |
| 2b2 Cys340-SOH/Cys342-S- -> disulfide + OH- | 40.9 | 6.3 | 9.8 | 7.2 | 13.0 | 31.3 | -1.9 | 39.7 |
| 2b2' Cys342-SOH/Cys340-SH -> disulfide + H2O | -12.9 | -20.3 | -20.9 | -20.8 | -19.2 | -14.1 | -21.6 | -12.3 |
| 2b2' Cys342-SOH/Cys340-S- -> disulfide + OH- | 46.6 | 8.5 | 11.2 | 7.0 | 13.3 | 35.4 | -1.5 | 44.7 |
| 2b2 with 2 explicit waters: SOH340/S342- .2H2O -> disulfide.OH-.2H2O (released scan end points) | -10.0 | -8.3 | -6.7 | -3.6 | -2.1 | -9.0 | -7.1 | -9.6 |
| 2c disulfide + 2 CH3SH -> dithiol + CH3SSCH3 (2W8N frame) | -5.0 | -2.6 | -3.2 | -3.1 | -3.5 | -4.4 | -2.0 | -6.6 |
| 2c same, each state in its own frame (N_SS -> O_SH) | -6.8 | -5.4 | -6.2 | -6.2 | -7.2 | -6.4 | -5.0 | -8.3 |
| 2c step 1: disulfide + CH3S- -> Cys340-SSCH3 / Cys342-S- | -20.4 | -11.2 | -12.7 | -12.1 | -13.5 | -14.7 | -6.4 | -21.8 |
| 2c step 1': disulfide + CH3S- -> Cys342-SSCH3 / Cys340-S- | -20.0 | -6.1 | -6.0 | -1.7 | -4.8 | -12.6 | 0.8 | -21.4 |
| 2c step 2: Cys340-SSCH3/Cys342-S- + CH3SH -> dithiol(S342-) ... -> N_S342m + CH3SSCH3 | 1.9 | 1.1 | 1.0 | 1.0 | 0.9 | 1.8 | 1.2 | 2.5 |
| 2c step 2': Cys342-SSCH3/Cys340-S- + CH3SH -> N_S340m + CH3SSCH3 | 4.1 | -1.4 | -2.7 | -6.8 | -5.6 | 1.8 | -3.8 | 5.0 |
| 2c complex: disulfide.CH3S- encounter complex -> mixed disulfide (released scan end points, attack at SG340) | -0.1 | -0.0 | 0.1 | 0.1 | 0.1 | -0.1 | -0.0 | -0.1 |
| 4 Cys340-SH + CH3S- -> Cys340-S- + CH3SH (2W8N frame) | -10.9 | -4.9 | -5.6 | -5.3 | -6.9 | -6.4 | -0.9 | -9.9 |
| 4 Cys342-SH + CH3S- -> Cys342-S- + CH3SH (2W8N frame) | -13.5 | -7.5 | -8.5 | -8.1 | -9.1 | -8.5 | -3.2 | -12.8 |
| 4 Cys340-SH + CH3S- -> Cys340-S- + CH3SH (2W8O frame) | -15.5 | -9.8 | -10.6 | -9.5 | -10.0 | -8.0 | -2.7 | -15.3 |
| 4 Cys342-SH + CH3S- -> Cys342-S- + CH3SH (2W8O frame) | -3.8 | -0.6 | -1.0 | -0.9 | -1.4 | -2.0 | 0.9 | -3.4 |
| 3 TS barrier: Cys342-S- + Cys340-SOH (2 waters), TS vs reverse end-point minimum | 1.2 | 1.9 | 2.2 | 2.3 | 1.3 | 1.6 | 2.3 | 1.4 |
| 3 same step, reaction energy between the two end-point minima of the TS (rev -> fwd) | -10.2 | -10.4 | -8.8 | -7.2 | -5.4 | -10.3 | -10.1 | -10.3 |

## 9. Failed, unconverged and deviating jobs (complete list, from FAILURES.txt)

- FAILURE 1: N_SS frequencies, first attempt: PCM Hessian cudaErrorMemoryAllocation (see log/N_SS.log); fixed with cutensor-cu12 + pcm.py d2S_required_memory*3 patch, rerun as job N_SS.freq
- FAILURE 2: O_SH frequencies, first attempt: same cudaErrorMemoryAllocation (job command was read before the cuTENSOR library path was added); rerun as O_SH.freq
- NOTE 3: O_SS staging step pullSH_4.8 hit the 50-step limit unconverged (conv False); used only as a starting geometry for the next stage, not as a stationary point
- FAILURE 4: O_SS staged job stopped after pullSH_3.8 because of an argument-order bug in my stage script (build.py delH); fixed and resumed as job O_SS2 (finished stages reused)
- NOTE 5: OH- frequencies: the helper removes 6 modes from an unfrozen molecule, which leaves none for a linear diatomic; ZPE taken by hand from the largest Hessian eigenvalue (recorded in small/OHm.opt.json)
- NOTE 6: CH3S- placement at SG342 of the 2W8N-frame disulfide: the in-line (backside) position along S340->S342 at 3.4 A lies 0.55 A from the Cys342 carbonyl O; best position within a 35-degree cone still has S...O 2.24 A (start geometry relaxed by the first scan point). At SG340 the backside is open (clearance 3.4 A).
- DEVIATION 7: neutral mixed disulfides (Cys-S-SCH3 with the other Cys as thiol) not computed, for time; only the anionic exchange products were queued
- NOTE 8: the VM was restarted during TS_SOH340w2 (first scan point, nothing saved); queue restarted and the job rerun from its start. Scan stage made resumable per point.
- FAILURE 9: TS_SOH340w2 TS optimisation, first attempt: crashed at start (pyscf geometric_solver recomputes the Hessian for hessian='file:' and failed with 'Unsupported dtype object' before any step). Scan and guess Hessian were kept; _make_hessian bypassed in tsstep.py and the TS stage rerun as job TS_SOH340w2.retry
- FAILURE 10: TS_SOH340w2.retry: geomeTRIC refuses TS optimisation with frozen atoms ('Rational function optimization does not support constraints'). Replaced the TS stage by my own partitioned-RFO optimiser in the Cartesians of the non-frozen atoms (redox/prfo.py; analytic initial Hessian, Bofill update); rerun as TS_SOH340w2.retry2. All TS optimisations in redox/ use this optimiser.
- FAILURE 11: TS_SOH340w2 (Cys342-S- + Cys340-SOH, two waters): NO TRANSITION STATE FOUND. Relaxed S...S scan 3.9->2.2 A is downhill after a 0.35 kcal/mol bump at 3.4 A (a scan maximum, not a TS; its soft negative Hessian mode, -53 cm-1, is water/CH2 motion). P-RFO from that point ran 80 steps unconverged and slid downhill toward the disulfide (S-S 2.43 A, E 4.6 kcal/mol below the scan start, 2 negative Hessian eigenvalues); the frequency job on that non-stationary point is meaningless. No IRC-type displacements run. Instead the scan end points were released and optimised as SOH340w2_R / SOH340w2_P.
- FAILURE 12: TS_Me340 (CH3S- attack at SG340 of the 2W8N-frame disulfide): NO TRANSITION STATE. Relaxed S(Me)...SG340 scan 3.0->2.2 A is monotonically downhill (-6.6 kcal/mol), no interior maximum, so no TS optimisation was attempted. Scan point 2.7 A hit the 60-step limit unconverged (conv False). Scan end points released and optimised as Me340_R / Me340_P.
- NOTE 13: second attempt at the Cys342-S- + Cys340-SOH (2 waters) TS as job TS_SOH340w2b: finer scan 3.9/3.75/3.6/3.5/3.4 A (3.9 and 3.4 points copied from the first scan), P-RFO now follows the Hessian mode with the largest overlap with the scanned S...S distance instead of the lowest mode.
- NOTE 14: TS_SOH340w2b (job 13) gave a converged stationary point with exactly one imaginary mode (-71 cm-1), accepted as TS; both displaced end points relaxed to minima with 0 imaginary modes. The P-RFO stage accepted the 3.50 A scan point at step 0 (gradient already below threshold).
- NOTE 15: the session was suspended twice (2026-12-15 during sp_item1; 2026-12-23 during sp_ox). The interrupted single-point batches were restarted; run_sp.py skips entries already in sp.json, so nothing finished was recomputed. Job order changed on resume: single points before the two remaining TS searches.
- FAILURE 16: TS_Me342 (CH3S- attack at SG342 of the 2W8N-frame disulfide): NO TRANSITION STATE. Relaxed S(Me)...SG342 scan 3.0->2.2 A is monotonically downhill (-5.7 kcal/mol), no interior maximum, so no TS optimisation was attempted. All five scan points converged. Start geometry was the off-axis placement of NOTE 6 (in-line backside position is blocked by the Cys342 carbonyl O), so this is not an in-line SN2 approach. Scan end points were not released/optimised (time).
- FAILURE 17: TS_SOH342w2 (reverse assignment: Cys340-S- attack on Cys342-S-OH, two waters, 2W8N frame): NO TRANSITION STATE. Relaxed S...S scan 3.3->2.2 A is monotonically downhill (-12.0 kcal/mol), no interior maximum, so no TS optimisation was attempted. All six scan points converged. The scan started at 3.3 A, which is already longer than the S...S distance of the water-free minimum N_SOH342_S340m (2.80 A), so a barrier at larger separation was not probed. Scan end points were not released/optimised.
- NOT DONE 18: one-water variant of the Cys342-S- + Cys340-SOH TS; CA-released dithiol from the 2W8N start; sulfenic-acid and mixed-disulfide minima in the 2W8O frame; eps 78.4 single points for PBE0, wB97X and M06-2X (B3LYP only); intrinsic-reaction-coordinate integration (end points come from displacement along the imaginary mode plus optimisation); single points and frequencies for the TS_Me342 and TS_SOH342w2 scan points.
- NOTE 19: queue markers ending in .FAILED (non-zero exit): N_SS, O_SH (failures 1, 2, rerun as *.freq), O_SS (failure 4, resumed as O_SS2), TS_SOH340w2, TS_SOH340w2.retry, TS_SOH340w2.retry2 (failures 9-11), TS_Me340 (12), TS_Me342 (16), TS_SOH342w2 (17). Unconverged geometry optimisations: O_SS.pullSH_4.8 (staging), TS_Me340.scan01 (2.7 A scan point), TS_SOH340w2.TS (rejected P-RFO point). All single points converged (no None entries in sp.json); def2-TZVPD never failed.

## 10. Uncertainty summary

- Functional spread (four functionals, def2-TZVPD, eps 4): 1-2 kcal/mol for neutral same-size comparisons, up to 7 kcal/mol for steps that move an anionic charge between sulfur and oxygen or between two sulfurs.
- Basis set: def2-SVP vs def2-TZVPD changes anion-involving reactions by 5-40 kcal/mol; SVP numbers for those are not usable.
- Dielectric (eps 4 vs 78.4, B3LYP): up to 4 kcal/mol for neutral steps, 4-10 kcal/mol for charged ones.
- Separate-fragment reactions (sections 5, 4): no translational/rotational entropy, continuum-only solvation of small ions; errors of 10 kcal/mol or more are plausible for rows with OH-.
- Model size: three residues, no Glu306, Asn205, NAD+ or protein field. Frozen-frame strain numbers are upper bounds on coupling, not free energies.
- Harmonic vibrational corrections use a partial Hessian and include modes below 60 cm-1; they are uncertain by about 1 kcal/mol per structure.

## 11. Files

- `redox/TAG.xyz/.json` input, `TAG.opt.xyz/.opt.json` optimised geometry with energy, convergence flag, ZPE, Gvib, n_imag, frequencies; `TAG.hessian.npy`, `TAG.hessian_raw.npy`; `TAG.freq.log`, `TAG.pyscf.log`.
- `redox/TS_*.scan.txt` and `TS_*.scanNN.*` relaxed scans; `TS_*.guess.*` scan-maximum guess and Hessian; `TS_*.TS.*`, `.fwd.*`, `.rev.*` TS and displaced end points; `TS_*.TS.prfo.log` optimiser log.
- `redox/sp.json` single points; `redox/reactions.txt` reaction definitions; `redox/collect.py`, `redox/tables.md`.
- `redox/jobs.txt`, `redox/queue.log`, `redox/done/` (markers; `.FAILED` = non-zero exit), `redox/log/`, `redox/FAILURES.txt`.
- Scripts: `redox/build.py`, `tsstep.py`, `prfo.py`, `ts.sh`, `sp.sh`, `freq.sh`, `stage_OSS.sh`, `queue.sh`, `geom.py`, `tsgeom.py`; parent helpers `qm/*.py`.
