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
