# Extension campaign (not completed baseline results)

All new structures are modelled, not experimentally observed catalytic complexes.
The original logs and failed searches remain intact. One GPU worker runs serially.

| Extension | Protocol | Acceptance and limitations |
|---|---|---|
| SSA attack | Outward Cys340 S–SSA aldehyde C relaxed scan from the thiohemiacetal | Interior maximum only supplies a TS guess; unconverged points remain scan-only |
| HNE oxidation | Frozen-cap P-RFO refinement from the previous 1.40 Å hydride scan geometry | Unrestrained-tail endpoints are archived; matched refinement holds terminal C9 at its saddle coordinates. Extra negative modes remain ambiguous |
| HNE Michael addition | Inward S–C3 scan from the connected oxidation reactant, TS refinement, frequencies and endpoint relaxations | Same charge, atom inventory and frozen set as oxidation before comparing energies |
| Michael-adduct trapping | Matched enolate/C2-protonated endpoints and explicit proton transfer; forward/reverse energies | A downhill adduct or a scan alone does not establish irreversibility or residence time |
| Cys340 proton transfer | Larger water-containing Cys340/Glu306 cluster with NAD+ and SSA | Modelled water bridge; compare identical composition/charge and both protonation states |
| Product-release chemistry | Larger hydrolysis-product cluster with Arg213/Arg334/Ser498 anchors | Proton return and local anchor detachment only; not a sampled release free energy/off-rate |

## First quantitative extension: acrolein reverse addition

The existing validated Michael saddle and its connected enolate endpoint have the
same 56-atom inventory, charge and frozen atoms. Their electronic energy difference
is 5.03 kcal/mol at B3LYP-D3BJ/def2-SVP and 4.73–9.73 kcal/mol across the four
reported def2-TZVP methods. This is **enolate → Michael TS**, not the barrier out
of the C2-protonated adduct. Protonation/deprotonation can alter the escape path.
These numbers do not establish irreversible human ALDH5A1 inhibition.

Raw inputs: `child/acr3/runs/ACR_14.TS.opt.*` and
`child/acr3/runs/ACR_14.rev.opt.*`; method values in adjacent `*.opt.sp.json`.
Recompute with `python3 scripts/reverse_barriers.py`.

## Classification

- A TS requires converged optimisation, the appropriate imaginary reaction mode,
  and endpoint checks. Extra negative modes are explicitly reported as ambiguity.
- Frequency-free, nonconverged, mismatched-boundary and incomplete profiles are not
  promoted to comparable barriers.
- Endpoint relaxations are connectivity checks, not a full IRC or an ensemble.
- Fresh-process Hessians, serial GPU use and failure-preserving output prefixes
  remain mandatory. New output metadata must not inherit a parent's frequencies.

## Prepared relay and detachment models

`qm/build_extensions.py` generates identical-composition endpoint pairs with an
explicit proton ledger, atom labels, charge, boundary constraints and sources:

| Model | Atoms | Charge | Added chemistry |
|---|---:|---:|---|
| Cys340 relay | 66 | -1 | Glu306 extended to CB; one bridging water; two-proton relay |
| HNE C2 relay | 81 | 0 | Two bridging waters; Glu306 → waters → enolate C2 |
| Acrolein C2 relay | 62 | 0 | Same three-proton relay as HNE |
| Product anchors | 83 | 0 | Arg213/Arg334/Ser498/Cys342 added to the hydrolysis product |
| Product relay | 86 | 0 | Same anchors plus a separate water for Glu306 → water → Cys340 proton return |

The starting Glu306-to-C2 separation is too long for a direct local proton hop.
The water placements are clash-screened hypotheses, not occupied crystal waters.
The 83-atom product model omits NADH, releases the artificial SSA carboxylate
freeze, and increases both carboxylate-carbon/arginine-anchor distances. These
restraints yield a local deformation profile, not a dissociation free energy.
The 86-atom extension adds a separate bridging water: the original hydrolysis
water oxygen is already incorporated into succinate. Its detachment scan is
blocked unless the intended proton-return contacts survive free optimisation.

Optimisation, contact checks and coupled-distance scans precede TS refinement.
Additional waters change the model; new barriers must use new matching references,
not subtract energies from the water-free baseline. Larger-region embedding and
method checks follow only when chemically connected stationary points exist.


## SSA attack extension: no interior maximum on the tested path

The outward S–C scan (`qm/ssa_R/dft/aSC.scan*.opt.*`) from 2.15 to 3.05 Å
rises monotonically by 3.4 kcal/mol relative to its first point. Free relaxation
of its outermost point returns toward the thiohemiacetal. This supplies no
attack TS and **does not prove globally barrierless attack**. The rearrangement
between the separate reactant pose and this covalent-pose route is unresolved.
The scan-point JSON files had inherited the parent thiohemiacetal's frequency
fields (they predate the metadata fix); those fields were removed and each file
records the correction. No Hessian exists for any scan point.

## HNE oxidation extension: connected but ambiguous saddle

`HOXc.rev`, `HOXc.TS`, and `HOXc.fwd` use the same 75 atoms, charge 0 and 12
frozen atoms. HNE C9 is held at its saddle position to prevent the large tail
collapse seen in the archived, unrestrained forward relaxation. Maximum frozen
coordinate drift among the endpoints is 0.00255 Å (numerical constraint drift,
not a different boundary model). The saddle was stationary before freezing C9;
its full saved Hessian is reprojected onto the smaller active subspace by
`qm/reproject_freq.py`, **not recomputed**. Provenance hashes are in the JSON.

At B3LYP-D3BJ/def2-SVP/C-PCM(4), the candidate lies 25.7 kcal/mol above the
connected noncovalent reactant; the forward thioester/NADH endpoint lies
8.3 kcal/mol below it. These are electronic candidate-state differences, not
validated activation free energies. The saddle retains negative modes at
−1119.6, −25.2 and −16.9 cm⁻¹. The reactant endpoint has a −26.8 cm⁻¹
Glu306 torsion. Displacing along it and reoptimising with `GAU_TIGHT`
(`HOXc.Rsoft.fwd`, `HOXc.Rsoft.rev`) lowers the energy by only 0.05–0.06 kcal/mol;
the `HOXc.Rsoft.fwd` Hessian still has one mode at −15.3 cm⁻¹. The product
endpoint has one mode at −11.1 cm⁻¹. Neither endpoint is a clean
frequency-confirmed minimum, and extra soft negative modes are not discarded
to claim validation. `HOXc.Rsoft.rev` has no Hessian.

Single points on these geometries (`qm/sp_hne_ox.json`; kcal/mol relative to
`HOXc.Rsoft.fwd`, electronic energies only):

| Method | Saddle candidate | Thioester + NADH |
|---|---:|---:|
| B3LYP-D3BJ/def2-SVP | 25.8 | −8.3 |
| B3LYP-D3BJ/def2-TZVP | 26.3 | −9.5 |
| PBE0-D3BJ/def2-TZVP | 24.0 | −10.8 |
| ωB97X-D3BJ/def2-TZVP | 31.5 | −12.2 |
| M06-2X-D3(0)/def2-TZVP | 30.2 | −11.1 |

The 24–32 kcal/mol spread is a method sensitivity range for an ambiguous
saddle, not a confidence interval or an activation free energy.

Endpoint relaxation gives S–C1 = 3.86 Å in the reactant and 1.80 Å in the product;
the aldehydic hydrogen is bonded to NAD C4 in the product. These are local
connectivity checks, not a full IRC or experimental catalytic observations.

The old Michael seed has a different tail pose and no C9 freeze.
`qm/prepare_hne_michael.py` therefore prepares `HMc.start.*` from the connected
oxidation reactant, snapping frozen coordinates to the saddle boundary within
0.00019 Å. No oxidation/Michael selectivity is inferred until matched, reviewed
paths exist.

### Matched HNE Michael scan: failed path, no transition state

The inward S–C3 scan from that seed (`qm/hne/HMc.scan00–08.*`, summarised in
`results/hne_michael_scan.csv`; B3LYP-D3BJ/def2-SVP, electronic energies relative
to the first scan point) does not give a usable Michael path:

| S–C3, Å | 4.5 | 4.0 | 3.5 | 3.0 | 2.75 | 2.5 | 2.3 | 2.15 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|
| ΔE, kcal/mol | 0 | 1.7 | 9.0 | 12.8 | 20.8 | 34.0 | 38.4 (unconverged) | 38.3 | 38.4 |
| S–C1, Å | 3.71 | 3.33 | 3.13 | 2.93 | 2.89 | 2.95 | 3.95 | 3.86 | 3.79 |

- The energy rises to a plateau near 38 kcal/mol with no resolved interior
  maximum and no adduct well. `qm/refine_scan.py` declined refinement because
  the 2.3 Å point did not converge in 60 steps (`HMc_refined.pipeline.json`).
- Between 2.5 and 2.3 Å the structure changes discontinuously (S–C1 jumps by
  1.0 Å; C2–C3 lengthens from 1.35 to 1.42 Å and on to 1.47 Å), so the scan is
  not a continuous reaction coordinate.
- In this oxidation-matched pose the aldehyde occupies the oxyanion hole and C9
  is frozen; presenting C3 to Cys340 moves the C4 hydroxyl by more than 3 Å.
  The cost is therefore dominated by pose strain in a protein-free cluster.
- The earlier ~6 kcal/mol scan estimate came from a different tail pose and
  boundary. Neither number is a barrier, and the two are not comparable.
  **HNE Michael-versus-oxidation selectivity remains unresolved**; a Michael
  path needs its own binding pose, which then cannot share this boundary.
- The scan was interrupted once at the 2.5 Å point and resumed from the saved
  2.75 Å geometry (`--start 5`); the partial files are in
  `qm/hne/interrupted_20261225/`.

### Relay endpoint optimisations: endpoint differences only

`relay_endpoints.json` (from `scripts/collect_extensions.py`) records each
relay pair and refuses an energy difference unless composition, charge, frozen
coordinates, method, proton ledger, geometry/SCF convergence and the intended
protonation all match. Current B3LYP-D3BJ/def2-SVP electronic differences,
product minus reactant, without frequencies or a connecting path:

| Pair | ΔE, kcal/mol | Geometry caveat |
|---|---:|---|
| Cys340-SH → water → Glu306 (66 atoms) | −16.8 | Reactant lost the S–H···water contact (S···O 4.5 Å); a second reactant seed built on the product heavy-atom pose (`cys_relay.RnearP`) is queued |
| HNE enolate → C2-protonated adduct (81 atoms) | −15.6 | Product needed a continuation run (`hne_c2_relay.Pcont`; the first 100-step run is kept as unconverged). The donor water leaves C2 after transfer (O···C2 5.6 Å); in the reactant its H···C2 distance is 2.5 Å |
| Acrolein enolate → C2-protonated adduct (62 atoms) | −4.6 | Both relay waters stay in contact in both endpoints (O···C2 3.1 Å in each). The product run was interrupted twice and finished from its last saved frame (`acr_c2_relay.P.resume`) |

These are not barriers, not reverse barriers and not evidence of irreversible
adduction. The HNE and acrolein values come from different clusters and are not
a substrate ranking. Interrupted optimiser logs are in
`qm/extensions/interrupted_2026122{6,7,8}/` (archive only); the product-relay
reactant was likewise resumed from its last saved frame.

Reproduce the evolving candidate table with:

```sh
python3 scripts/collect_extensions.py --output-dir reproduced-results
env/bin/python scripts/test_qm_helpers.py
```

Missing frequencies remain explicit. `n_imag` uses the historical −20 cm⁻¹
threshold; all raw negative modes are separately counted, including softer modes.
Vibrational corrections exclude negative modes and use a 100 cm⁻¹ quasi-harmonic
floor; they are not full protein/solution Gibbs free energies.
