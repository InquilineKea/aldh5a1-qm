# Publication status and provenance

Public repository: https://github.com/InquilineKea/aldh5a1-qm

The baseline contains calculations completed before the extension campaign.
Extension jobs and unreviewed outputs are not silently folded into its conclusions.
All calculations are computational extrapolations from modelled geometries.

## File distribution

| Destination | Contents | Status |
|---|---|---|
| GitHub | Code, compact inputs/results, optimised XYZ/JSON files, frequency output and Hessians | Prepared for review via pull request |
| Zenodo | Sanitised QM archive with full scientific logs/failures; MD archive with trajectories and model files | Local staging only; no published record or DOI |

`archive_manifest.json` records filenames, member counts, sizes, checksums and
exclusions for the local Zenodo upload candidates. Full PDB snapshots and verbose run logs are preserved in the archives rather than ordinary Git; frequency summaries remain versioned.

Files in `dist/` are intentionally
not tracked in ordinary Git. They are not available from Zenodo until an actual
record link is added here.

Excluded from public archives: copied journal full texts, software environments,
session prompts, installation logs, temporary directories and credentials. Failed
scientific calculations, unconverged structures and ambiguous saddle candidates
are retained. Source PDBs remain credited to their original depositors.

## User-authorized conversation transcript

At the user's explicit request, [CONVERSATION.md](CONVERSATION.md) preserves the
user-visible message bodies verbatim, including their scientific questions and
explanatory answers, plus recorded question-card options and selections. Speaker
headings and UTC timestamps are added for navigation. Its header gives the fixed
snapshot cutoff and verification scope.

This is an explicit exception for public conversation text in GitHub, not for
internal instructions, private reasoning, tool logs, identity metadata or secrets.
Those remain excluded. Existing Zenodo archive candidates predate this transcript
and are unchanged. Earlier provisional or incorrect statements are retained as a
historical record; the audited report and extension notes govern interpretation.

## Audit changes from the session's earlier report

- Two independent MD velocity seeds per variant; four correlated site/seed observations.
- HNE's reactant and scans were not frequency-confirmed; no selectivity inference.
- Method/region ranges are sensitivities, not calibrated ±5–6 kcal/mol error bars.
- A small-loop strain comparison is not a redox-switch rearrangement barrier.
- NADH removal before hydrolysis is a model assumption, not observed release.
- Historical child reports contain provisional claims superseded by `REPORT.md`.
- New optimisations discard inherited frequency fields and record SCF convergence;
  the raw historical metadata is preserved, not retroactively certified.

## Before a Zenodo publication

Owner confirmation is needed for creator names/identifiers and reuse licenses.
A Zenodo access token is needed to upload through the API. A versioned deposit
should include this repository's exact reviewed commit, the archival manifest,
and a relation to the repository. No citation metadata, authorship, DOI or license
has been invented. An upload draft is not a published record.

Official documentation: https://developers.zenodo.org/
