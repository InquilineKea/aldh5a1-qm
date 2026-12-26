# Aldehyde oxidation versus aldehyde-mediated inhibition in human ALDH5A1 (SSADH): QM-cluster and MD study

**Publication audit:** preliminary, AI-assisted computational results; not peer reviewed. Historical child reports contain superseded interpretations. No enzyme rate constants, selectivity for HNE, or variant effects are established.

All energies are kcal/mol. Unless stated otherwise they are electronic energies in C-PCM (ε = 4) on B3LYP-D3(BJ)/def2-SVP geometries.
Nothing in this report is a free energy of the enzyme reaction: there is no conformational sampling of the reacting system.

## 1. Evidence tiers used throughout

| Tier | Meaning | What is in it |
|---|---|---|
| H | Direct experiment on human ALDH5A1 | Crystal structures 2W8N (Cys340–Cys342 disulfide), 2W8O (reduced), 2W8P/2W8Q/2W8R (C340A; SSA; ADP part of NAD+). Kim et al., EMBO J 2009 (PMID 19300440): oxidation inactivates, DTT reactivates WT but not C342A. Cesaro et al., Protein Sci 2024 (PMID 39731543): ordered bi-bi mechanism with NAD+ first, partial SSA substrate inhibition, a reversible Cys340–NAD+ species, apparent pKa values near 6.5–7 and 9–10 (residue assignment uncertain). |
| R | Rodent enzyme | Rat brain mitochondrial SSADH: acrolein inhibits irreversibly/non-competitively (IC50 ≈ 15 µM), HNE inhibits (IC50 ≈ 110 µM), crotonaldehyde and trans-2-hexenal do not at 100 µM (PMID 12527414). Recombinant rat SSADH oxidises HNE and other 2-alkenals. |
| M | Modelled geometry | Nicotinamide half of NAD+ (transplanted from human ALDH2 1O04/1O01); wild-type Cys340 next to substrate; every reactive pose; all enal poses; the catalytic water; H180Y and P182L side chains. |
| C | Computation on M | Every energy, barrier and MD statistic below. |

No human structure shows wild-type Cys340 with a substrate, and none resolves the nicotinamide ring. There are no human kinetic data for HNE, acrolein or crotonaldehyde with ALDH5A1 in the evidence collected here.
Poses were built by placement and restrained relaxation, not scored docking, and no pose is used as evidence of turnover.

## 2. Models and methods

| Item | Choice |
|---|---|
| Geometries, frequencies | B3LYP-D3(BJ)/def2-SVP, C-PCM ε = 4, GPU4PySCF 1.9.3, geomeTRIC; truncation atoms frozen; partial-Hessian frequencies in a fresh process |
| Single points | B3LYP-D3BJ, PBE0-D3BJ, ωB97X-D3BJ, M06-2X-D3(0) with def2-TZVP; B3LYP also def2-TZVPD |
| SSA oxidation cluster | 60 atoms, charge −1: Cys340, Glu306 (protonated), Asn205, nicotinamide–ribose fragment, SSA |
| SSA hydrolysis cluster | 45 atoms, charge −2: thioester, Glu306 carboxylate, Asn205, one water; reduced nicotinamide removed |
| Enal clusters (child sessions) | acrolein 56, crotonaldehyde 59, HNE 75 atoms, same residue set |
| Region sensitivity | 121-atom (M) and 203-atom (L) shells around the 60-atom SSA structures, shells relaxed with GFN2-xTB, B3LYP-D3BJ/def2-SVP single points |
| Redox models | Cys340–Val341–Cys342 loop from 2W8N and 2W8O, 33–41 atoms |
| MD | 2W8Q-based dimer with NAD+ and SSA, WT/H180Y/P182L, amber14SB/TIP3P/GAFF2, 12 ns + 5 ns per variant |

A structure is called a **validated TS** only if the optimisation converged, it has exactly one imaginary mode, and relaxations along that mode in both directions reach the intended end points.
Negative modes softer than about 30 cm⁻¹ are listed, not hidden; a reaction mode plus such soft modes is called **ambiguous**.

## 3. SSA productive pathway

### 3.1 Thiohemiacetal and hydride transfer (60-atom cluster, Cys340 thiolate / Glu306-H)

| State | Modes < 0, cm⁻¹ | B3LYP/SVP | B3LYP/TZVP | B3LYP/TZVPD | PBE0/TZVP | ωB97X/TZVP | M06-2X/TZVP | ΔZPE |
|---|---|---|---|---|---|---|---|---|
| Reactant complex (thiolate + aldehyde) | none | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Thiohemiacetal | −21 | +2.1 | +2.1 | +1.6 | +2.9 | +6.4 | +5.1 | +0.7 |
| Hydride-transfer TS | −871, −19, −5 | +8.8 | +10.1 | +9.8 | +8.2 | +17.9 | +16.5 | −1.9 |
| Thioester + NADH | −14 | −18.4 | −19.7 | −19.6 | −21.0 | −21.2 | −18.6 | −0.1 |

- Measured from the thiohemiacetal, the hydride-transfer barrier is 6.7 (B3LYP/SVP) and 5.4–11.5 across the TZVP functionals.
- The TS is **ambiguous**, not a clean first-order saddle: two extra soft modes (−19, −5 cm⁻¹). The 871i mode is the aldehyde H moving to NAD+ C4 (C–H 1.28 Å, H–C4 1.46 Å), and relaxations from it reach the thiohemiacetal and thioester + NADH.
- The thiohemiacetal has one soft negative mode (−21 cm⁻¹), so it is not a strictly confirmed minimum. The hybrid functionals with more exact exchange place it 5–6 above the reactant complex.
- **Cys340 attack TS: not located.** The S–C scan showed no interior maximum before it was stopped; the attack step has no computed barrier.

### 3.2 Protonation states

Reactant complex, same 60 atoms, proton moved between Glu306 and Cys340 (both optimised; the thiol form keeps a −20 cm⁻¹ soft mode):

| State | B3LYP/SVP | B3LYP/TZVP | B3LYP/TZVPD | PBE0/TZVP | ωB97X/TZVP | M06-2X/TZVP | ΔZPE |
|---|---|---|---|---|---|---|---|
| Cys340 thiolate / Glu306-H | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Cys340 thiol / Glu306 carboxylate | +4.7 | −1.2 | −2.2 | +3.8 | +3.0 | +4.7 | −2.7 |

The two protonation states are within 5 of each other and the sign depends on functional and basis set, so the cluster does not decide which is the resting state. Cys340 SG and Glu306 OE2 are 6 Å apart in both structures.

The thiolate needed for attack was assumed, with Glu306 carrying the proton. A proton-transfer path Cys340 → water → Glu306 was not computed (no bridging water in the 60-atom cluster).

### 3.3 QM-region sensitivity of the hydride step (B3LYP-D3BJ/def2-SVP, relative to the thiohemiacetal in the same region)

| Region | TS | Thioester + NADH | Note |
|---|---|---|---|
| 60 atoms | +6.7 | −20.5 | optimised |
| 121 atoms, shell frozen as relaxed around the thiohemiacetal | +15.0 | −13.7 | single points |
| 121 atoms, shell relaxed around each state | +4.9 | −25.3 | single points |
| 203 atoms, shell frozen as relaxed around the thiohemiacetal | +4.2 | −13.9 | single points, direct SCF (density-fitted runs exceeded GPU and host memory) |

The 121-atom barrier spans 4.9–15.0 depending only on how the surrounding shell is relaxed, while the 203-atom model with a frozen shell gives 4.2. The barrier therefore falls in 4–7 in three of four region treatments, and the 15.0 outlier shows that an unrelaxed shell can add about 10. The product energy moves by 12 between treatments. Shell geometries are GFN2-xTB, and no region larger than 60 atoms was optimised with DFT.

### 3.4 Acyl-enzyme hydrolysis (45-atom cluster, no NADH)

| State | Modes < 0, cm⁻¹ | B3LYP/SVP | B3LYP/TZVP | B3LYP/TZVPD | PBE0/TZVP | ωB97X/TZVP | M06-2X/TZVP | ΔZPE |
|---|---|---|---|---|---|---|---|---|
| Thioester + water, relaxed from the TS | −30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Thioester + water, independent optimisation | −9 | +2.6 | +0.5 | +0.1 | +0.3 | 0.0 | +0.2 | −0.4 |
| TS: water attack, proton to Glu306, S–C cleavage | −738 only | +15.3 | +20.5 | +20.9 | +17.8 | +20.2 | +17.5 | −2.1 |
| Succinic acid + Cys340 thiolate + Glu306-H | none | +1.1 | +5.6 | +5.1 | +3.7 | +3.6 | +0.3 | +2.0 |

- The TS has one imaginary mode and both relaxations reach the intended end points (O–C 1.77 Å, S–C 1.93 Å, water H shared 1.23/1.19 Å between water O and Glu306 OE2). The reactant end point keeps a −30 cm⁻¹ soft mode, so the barrier is defined to within the 0–2.6 spread between the two reactant structures.
- **Correction to the interim value:** 15.3 is the def2-SVP number. With def2-TZVP it is 17.5–20.5, a +5 basis-set shift for this anionic system.
- No tetrahedral intermediate is a minimum in this model; the step is concerted.
- Removing the reduced nicotinamide before hydrolysis is an assumption taken from other ALDH enzymes. With NADH kept in the cluster, four different models failed: the water drifted to Glu306 or the scan only rose (+35 at O–C 1.6 Å). These are recorded as failures (`qm/hyd/dft/HAT*`, `TI*`, `B.RC*`, `BAT*`, `CAT*`), not as barriers.
- The hydrolysis and hydride barriers come from different clusters with different charges and cannot be ranked. This study does not identify the rate-limiting step.

### 3.5 Product release

Not computed. The last state modelled is succinic acid bound next to the Cys340 thiolate and protonated Glu306. Proton return from Glu306, succinate departure from Arg213/Arg334/Ser498 and NADH exchange need a sampled protein model.

### 3.6 Cys340–NAD+ adduct

With SSA held at its 2W8Q crystal position, Cys340 thiolate adds to NAD+ C4: −12.2 (B3LYP/SVP), −8.1 to −15.0 across methods; the adduct has no frequency calculation. In the HNE and acrolein clusters the same adduct lies at −7.4 and −1.5 to −7.7.
This is the computed counterpart of the reversible Cys340–NAD+ species reported for the human enzyme (tier H); the calculation does not show that they are the same species.

## 4. Enals: oxidation versus Michael addition (child sessions)

For acrolein and crotonaldehyde, energies are relative to each substrate's lowest frequency-confirmed reactant complex. HNE uses an optimised but not frequency-confirmed reference. B3LYP/SVP with the def2-TZVP range over four functionals in brackets unless explicitly labelled otherwise.

| | Acrolein | Crotonaldehyde | HNE |
|---|---|---|---|
| Thiohemiacetal | not a minimum | not a minimum | not a minimum |
| Michael TS (S–C3) | 6.3 (5.4–10.0), validated, 142i | 11.2 (9.6–13.3), validated, 180i | ≤ ~6, coarse scan only |
| Michael enolate adduct | +1.3 (−2.5 to +1.9) | +7.4 (+2.9 to +7.0) | +1.4 (ωB97X/TZVP), no frequencies |
| C2-protonated adduct | −1.0 (−5.7 to −12.7) | not run | −2.7 (ωB97X/TZVP), no frequencies |
| Oxidation: concerted S–C1 formation + hydride transfer | 14.5 (11.7–20.6), validated, 867i | 18.0 (14.5–23.1), **not validated** (second mode −32) | scan maximum +23.7 (+25.2, +29.2), **upper bound, no TS** |
| Thioester + NADH | −13.3 (−11.0 to −17.8) | −12.7 (−11.0 to −17.5) | −10.4 (−9.9, −17.8) |

- **Acrolein** is the only enal with both TSs validated: Michael addition is 6–11 lower than oxidation with every functional.
- **Crotonaldehyde:** the methyl group raises the Michael barrier by 3–5 and makes the enolate uphill. The oxidation number is a candidate energy only.
- **HNE:** neither barrier is a validated TS, so the HNE numbers do not establish pathway selectivity. They are bounds from scans.
- Irreversibility was not computed. Some C2-protonated adduct energies are downhill, but the sign varies by substrate and method. A proton was relocated from Glu306 in the endpoint models; the intervening proton-transfer pathway was not computed in this baseline.
- Relation to tier R: acrolein > crotonaldehyde in Michael reactivity matches the direction of the rat inhibition data. Rat SSADH also oxidises HNE, which a +24 upper bound neither supports nor excludes. None of this is human kinetic evidence.
- Not run: trans-2-hexenal, 4-hydroxyhexenal.

Full tables: `child/acr3/RESULTS_phase2.md`, `child/acr3/runs3/RESULTS_phase3.md`, `child/hne2/run2/RESULTS2.md`, `child/hne3/run3/RESULTS3.md`.

## 5. Cys340–Cys342 redox switch (child session, `child/redox/RESULTS.md`)

| Step | Energy (four functionals, def2-TZVPD) | Status |
|---|---|---|
| Disulfide in 2W8N backbone vs forced into 2W8O backbone | +101 rigid, +25 with backbone carbons released | minima |
| Dithiol in 2W8O vs 2W8N backbone | +1.8 | minima |
| Dithiol + H2O2 → disulfide + 2 H2O | −71 to −78 | reaction energy |
| Cys340-SH + H2O2 → Cys340-SOH + H2O | −54 to −56 | reaction energy; TS not found |
| Cys340-SOH + Cys342-SH → disulfide + H2O | −22 to −23 | reaction energy |
| Cys342-S⁻ attack on Cys340-SOH, two waters | barrier 1.3–2.3 | validated TS, 71i |
| Disulfide + 2 CH3SH → dithiol + CH3SSCH3 | −2.0 to −7.2 | reaction energy |
| CH3S⁻ attack on the disulfide | no barrier found | scans downhill |

The disulfide itself is tier H. The computed sulfenic-acid closure path has a low barrier in its small model. The rigid/released-backbone comparisons demonstrate strain sensitivity, not a loop-rearrangement barrier; they cannot identify what limits redox switching. The model has three residues, no Glu306, NAD+ or protein field; anionic steps move by 5–40 with basis set.

## 6. H180Y and P182L (child session, `child/md/RESULTS.md`)

- His180 and Pro182 are about 32 Å from the active site of their own subunit and about 7 Å from the partner subunit's residues 498–501, next to the Ser498 substrate anchor.
- 82 WT-versus-variant comparisons of active-site geometry: none exceeds the noise. There are two independent velocity seeds per variant, each with two interacting active sites: four site/seed observations, not four independent simulations. The exploratory comparison cannot show equivalence, and within-dimer correlation is not accounted for as an independent replication level.
- Sites keeping the SSA aldehyde at Cys340: WT 1 of 4, H180Y 3 of 4, P182L 0 of 4. Pose loss happens once per site and differs more between replicas than between variants.
- **No variant-specific QM barriers were computed.** With pose retention this noisy, a barrier on one snapshot per variant would measure the snapshot, not the mutation. Whether these variants change the barrier is unresolved here.
- Out of reach: folding, tetramer stability and slow allosteric effects. Both variants were built on the WT backbone.

## 7. Uncertainty

| Source | Size | Basis |
|---|---|---|
| Functional (TZVP) | ±3 on barriers; up to 8 for thiolate-versus-covalent balance | sections 3.1, 3.4, 4 |
| Basis set, SVP → TZVP | +1 (hydride), +5 (hydrolysis), 5–40 for anionic redox steps | sections 3, 5 |
| QM region and shell relaxation | 4.2–15.0 for the SSA hydride barrier; 12 on its reaction energy | section 3.3 |
| Zero-point energy | −2 to −2.6 on H-transfer barriers | sections 3.1, 3.4 |
| Soft negative modes | affects classification of several stationary points | listed per table |
| Geometry of TS bonds | not estimated: one functional used for all geometries | — |
| Pose and conformational sampling | not quantified; one modelled pose per substrate | — |

The previously suggested ±5–6 working error bar was a heuristic, not a statistical confidence interval or validated accuracy bound. The observed method/region ranges above should be reported directly; total uncertainty remains unquantified and may be larger. Differences below that between substrates or steps should not be interpreted. Vibrational Gibbs corrections with frozen atoms are in `results/` and are not used for conclusions.

## 8. What this study does and does not support

Supported at the cluster level:
1. The sampled SSA cluster has a near-stationary thiohemiacetal and an ambiguous, connected hydride saddle roughly 5–12 above it. The sampled enal searches did not locate stable thiohemiacetals; only acrolein has a validated concerted oxidation TS.
2. For acrolein, Michael addition to Cys340 has a lower barrier than oxidation with every functional tested.
3. β-Methyl substitution (crotonaldehyde) makes Michael addition slower and its adduct less stable.
4. The NADH-omitted hydrolysis cluster has a validated concerted TS at 15–21 with Glu306 as general base. NADH departure was assumed, not demonstrated.
5. Disulfide closure from Cys340-SOH is nearly barrierless.

Not supported:
- Any statement about human ALDH5A1 turnover or inhibition by HNE, acrolein or crotonaldehyde.
- HNE pathway selectivity; the rate-limiting step for SSA; any effect of H180Y or P182L on barriers or access.
- Cys340 attack barrier for SSA, proton-transfer paths, product release, irreversibility of adducts.

## 9. Files

Raw scientific logs and trajectories are in the archival packages; GitHub carries compact results and scripts. See `publication/README.md` for deposit status and exclusions.

| Path | Content |
|---|---|
| `qm/*.py`, `qm/queue.txt`, `logs/gpuq.log` | scripts, exact job list and run log |
| `qm/ssa_R/`, `qm/ssa_S/`, `qm/hyd/`, `qm/region*/` | SSA inputs (`.xyz` + `.json` with atom labels, charge, frozen atoms), optimised structures (`*.opt.xyz/json`), TSs, scans, `*.hessian.npy`, `*.freq.out`, optimiser logs, `*.NOTE` failure notes |
| `results/ssa_structures.csv` | every parent structure: energy, convergence, negative modes, ZPE, Gvib, Hessian present |
| `results/ssa_single_points.csv`, `results/ssa_profiles.csv` | all single points; the tables of section 3 (`scripts/collect.py` regenerates them) |
| `child/acr3/`, `child/hne*/`, `child/redox/`, `child/md/` | child-session inputs, outputs and reports |
| `structures/`, `evidence/` | PDB entries used; citations to the human papers (full texts excluded from publication) |
| `README_env.md` | software versions and the GPU4PySCF memory patch |
