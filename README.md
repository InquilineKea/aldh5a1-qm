# ALDH5A1: aldehyde oxidation and competing covalent chemistry

**Preliminary, AI-assisted computational research; not peer reviewed.**
The calculations, code and prose here were produced by the Devin coding agent
over 2026-12-13 to 2026-12-25. The human contribution was the specification:
the question, the chemical steps to examine, the variants to compare, and the
rule that bound poses are not evidence of turnover. No result below has been
independently checked.

This repository contains inputs, structures, frequency results and analysis code
for human ALDH5A1 (SSADH) QM-cluster models and exploratory dimer MD.
It is not experimental evidence of human enzyme turnover or inhibition.

## What is and is not established

Read this before any table. The file count is large because computed geometries,
Hessians and logs are kept; the number of settled questions is small.

| Question asked | Status |
|---|---|
| Does Cys340 attack the aldehyde, and at what cost? | **Not computed.** The S-C scan showed no interior maximum before it was stopped, so this step has no barrier at any level. Half the productive pathway is therefore missing. |
| Hydride transfer to NAD+ for succinic semialdehyde | **Partial.** 5.4 to 11.5 kcal/mol from the thiohemiacetal across functionals, but the saddle point is **ambiguous** by this repository's own definition: two extra soft modes (-19, -5 cm-1) besides the 871i reaction mode. The thiohemiacetal itself keeps a -21 cm-1 mode, so it is not a confirmed minimum either. |
| Which protonation state is the resting state? | **Undecided.** The two states are within 5 kcal/mol and the sign flips with functional and basis set. |
| Does an enal prefer Michael addition over oxidation? | **Established for acrolein only**, where both transition states are validated and Michael addition is 6 to 11 lower with every functional. Crotonaldehyde's oxidation TS is not validated. |
| Is HNE a substrate or an inhibitor? | **Not established.** Neither HNE barrier is a validated transition state; both numbers are bounds from coarse scans. No selectivity follows from them. |
| Do H180Y and P182L change the barrier? | **Unresolved.** 82 WT-versus-variant active-site comparisons, none above noise, from four site/seed observations that are not four independent simulations. No variant-specific QM barriers were computed, deliberately: with pose retention this noisy, a barrier on one snapshot would measure the snapshot. |
| Is the Cys340-Cys342 disulfide real? | **Yes, from experiment** (structure 2W8N), not from this work. The computed closure path is a three-residue model with no Glu306, no NAD+ and no protein field. |

Two further limits apply to every number here. Nothing in this repository is a
free energy of the enzyme reaction: there is no conformational sampling of the
reacting system. And the hydride barrier moves between 4.2 and 15.0 kcal/mol
depending only on how the surrounding shell is treated, so the cluster size is
not converged.

Closing the two open chemistry questions means new transition-state searches and
IRC work, which is days of compute. None of it was done when this summary was
written.

## Start here

- [Audited baseline report](REPORT.md): evidence tiers, numerical results and limitations.
- [Experimental sources](evidence/README.md): human studies, rodent observations and structure provenance.
- [Environment recipes](README_env.md): QM/MD software and the GPU memory workaround.
- [Extension scope](EXTENSIONS.md): HNE TS refinement, adduct reversal/protonation and water-mediated proton transfer/product detachment.
- [Reading the frequency results](INTERPRETING.md): what imaginary modes of different sizes mean and how the status labels are defined.
- [Verbatim session conversation](publication/CONVERSATION.md): user-requested transcript, including the original scientific questions and explanatory answers; historical claims are not independently validated.
- [Publication inventory](publication/README.md): what is versioned here versus staged for Zenodo.

## Interpretation rules

| Evidence | Scope |
|---|---|
| Human experiments | Human crystal structures and the cited human biochemical studies |
| Rodent experiments | Rat inhibition/oxidation observations; not transferred to human kinetics |
| Modelled geometry | Restored Cys340, transplanted nicotinamide, reactive poses and catalytic waters |
| Computation | All reported energies and MD statistics |

A scan maximum is **not** a transition state. Extra negative modes, incomplete
optimisations and failed paths are retained. Bound poses do not demonstrate
catalytic turnover. Electronic cluster energies are not enzyme activation free
energies, and barriers from different chemical compositions cannot establish a
rate-limiting step. Numerical sensitivity ranges are not confidence intervals.

The exploratory MD comprises **two independent velocity seeds per variant**, with
two interacting active sites in each dimer. Four site/seed observations are not
four independent simulations. The absence of a detected difference does not
establish WT/H180Y/P182L equivalence.

## Files

| Path | Contents |
|---|---|
| `structures/` | PDB provenance/checksums and explicitly modelled NAD placements |
| `qm/` | XYZ/JSON inputs, optimised geometries, Hessians, frequency output and parent scripts |
| `child/` | Historical enal, redox and MD work packages, including failed/ambiguous attempts |
| `results/` | Machine-readable baseline energies, profiles and status tables |
| `scripts/` | Structure preparation, MD and collection scripts |
| `publication/` | Archival manifest, exclusions and deposit status; no DOI has been assigned |

**Historical child reports are laboratory notes, not authoritative conclusions.**
Their provisional claims are superseded by the audited report. In particular,
HNE scan heights do not establish selectivity and small-cluster redox energies do
not establish which enzyme process limits switching.

## Reproduce without running new quantum calculations

From the repository root, Python 3 is sufficient to regenerate the parent tables:

```sh
python3 scripts/collect.py --output-dir reproduced-results
python3 scripts/check_publication.py
```

The collection script preserves raw negative frequencies; historical `n_imag`
fields used a -20 cm^-1 cutoff and must not be interpreted as a count of all
negative modes. Hessian/frequency provenance is checked separately.

## Run a new calculation

Follow [README_env.md](README_env.md) first. Run from the repository root, use a
new output prefix, and run only one GPU calculation at a time. For example:

```sh
mkdir -p reproduced-qm
export LD_LIBRARY_PATH="$PWD/env/lib/python3.10/site-packages/cutensor/lib:${LD_LIBRARY_PATH:-}"
env/bin/python qm/run_opt.py qm/ssa_R/dft/aRC.opt.xyz reproduced-qm/ssa_rc
env/bin/python qm/run_freq.py reproduced-qm/ssa_rc
```

`*.xyz` inputs require adjacent `*.json` metadata: atom labels, total charge and
zero-based frozen-atom indices. `qm/ts_pipe.sh` uses fresh processes for Hessians
and frozen-cap P-RFO refinement; a completed pipeline still needs endpoint
chemistry review. Legacy child scripts may require their original working
directories and environment-specific paths; retain the supplied outputs for
comparison rather than treating them as a universal installation recipe.

## Publication and reuse

The owner authorised a public GitHub repository and a Zenodo deposit for the
large files. The deposit is **not yet published**. Code/data licenses, creator
metadata and the final release identity still need owner confirmation; no license
or DOI is implied by this public staging. Third-party structures and software
retain their original terms. Copied journal full texts, virtual environments,
credentials and session prompts are not redistributed.
