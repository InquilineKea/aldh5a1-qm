# Extension campaign (not completed baseline results)

All new structures are modelled, not experimentally observed catalytic complexes.
The original logs and failed searches remain intact. One GPU worker runs serially.

| Extension | Protocol | Acceptance and limitations |
|---|---|---|
| SSA attack | Outward Cys340 S–SSA aldehyde C relaxed scan from the thiohemiacetal | Interior maximum only supplies a TS guess; unconverged points remain scan-only |
| HNE oxidation | Frozen-cap P-RFO refinement from the previous 1.40 Å hydride scan geometry | Release terminal C9; final Hessian and connected endpoints required |
| HNE Michael addition | Finer S–C3 scan, TS refinement, frequencies and endpoint relaxations | Same charge, atom inventory and frozen set as oxidation before comparing energies |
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

The starting Glu306-to-C2 separation is too long for a direct local proton hop.
The water placements are clash-screened hypotheses, not occupied crystal waters.
The 83-atom product model omits NADH, releases the artificial SSA carboxylate
freeze, and increases both carboxylate-carbon/arginine-anchor distances. These
restraints yield a local deformation profile, not a dissociation free energy.

Optimisation, contact checks and coupled-distance scans precede TS refinement.
Additional waters change the model; new barriers must use new matching references,
not subtract energies from the water-free baseline. Larger-region embedding and
method checks follow only when chemically connected stationary points exist.
