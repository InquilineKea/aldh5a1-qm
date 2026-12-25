# Reading the frequency results

Explanatory notes for readers of the tables in [REPORT.md](REPORT.md) and
[EXTENSIONS.md](EXTENSIONS.md). General background plus this study's own
numbers; nothing here is experimental evidence about human ALDH5A1.

## What an imaginary frequency is

A harmonic frequency is proportional to √(curvature / reduced mass) along a
normal mode. If the energy goes *down* along a mode, the curvature is negative
and the frequency is imaginary. It is written `871i` in text and stored as a
negative number (`-871`) in the JSON files.

- A minimum has no imaginary modes.
- A first-order saddle point (transition state) has exactly one.

## Size classes seen in this study

| Size | Examples | Meaning |
|---|---|---|
| ~800–1500i | 871i (SSA hydride transfer), 1120i (HNE oxidation candidate), 738i (SSA hydrolysis) | Reaction mode dominated by a hydrogen moving between two heavy atoms |
| ~100–200i | 142i (acrolein Michael), 180i (crotonaldehyde Michael), 71i (sulfenic acid → disulfide) | Reaction mode in which heavy atoms move (S–C or S–S bond formation) |
| ~5–30i | 27i, 25i, 17i, 15i, 11i | Nearly flat collective motion, here mostly Glu306 side-chain torsion |

## Why hydride and proton transfers are near 1000i

- **Light atom.** The mode is almost purely one hydrogen moving; heavy atoms
  barely move. Ordinary C–H stretches (~2900–3000 cm⁻¹) are the highest
  organic vibrations for the same reason.
- **Sharp barrier top.** The hydrogen sits ~1.3–1.4 Å from both carbons.
  A small displacement partly re-forms a strong C–H bond, so the barrier is
  narrow and steeply curved.

The frequency does not measure barrier height: SSA is 6.7 kcal/mol at 871i,
the HNE candidate about 26 kcal/mol at 1120i (B3LYP-D3BJ/def2-SVP, electronic).

A high imaginary frequency indicates possible hydrogen tunnelling. The Wigner
factor 1 + (hν/k_BT)²/24 at 298 K is 1.7 for 871i and 2.2 for 1120i, equivalent
to lowering the barrier by 0.3–0.5 kcal/mol. **No tunnelling correction is
applied to any number in this repository**; it is small next to the model
uncertainty. No kinetic isotope effect measurement for human ALDH5A1 is cited
in this study.

## What the small extra modes mean

They are flat directions, not second reactions. Following the 27i mode of the
HNE reactant end point and reoptimising with tighter criteria lowered the
energy by 0.05 kcal/mol and left a 15i mode (`qm/hne/HOXc.Rsoft.*`).

Causes in these models:

- loose optimisation thresholds (`GAU_LOOSE` for minima);
- numerical noise from the DFT grid and the C-PCM cavity, which matters most
  for soft modes;
- frozen boundary atoms that replace the missing protein.

Why they are still reported:

- **Definition.** With extra negative modes the structure is formally not the
  stationary point it is labelled as. Such saddles are called *ambiguous*, not
  *validated*.
- **Thermal corrections.** Soft modes dominate vibrational entropy, so ZPE and
  vibrational Gibbs corrections for those structures are less reliable than
  the electronic energies. Corrections here use a 100 cm⁻¹ floor and are
  vibrational-only.
- **Conformers.** A small imaginary mode can lead to a different nearby
  conformer. Each case must be checked, not assumed harmless.

## Terms used in the tables

| Term | Meaning here |
|---|---|
| Validated TS | Converged saddle optimisation, one imaginary mode, completed Hessian, and relaxations in both directions reaching the intended end points |
| Ambiguous saddle | As above but with additional soft negative modes |
| Candidate | Optimised or located structure lacking one of the checks |
| Scan maximum / upper bound | Highest point of a constrained scan; not a transition state |
| `n_negative_raw` | Count of all negative modes |
| `n_imag` | Count below −20 cm⁻¹ (reporting threshold only) |
