# ALDH5A1 holo-dimer MD: WT vs H180Y vs P182L — active-site accessibility and pre-organisation

## 1. What was run

| item | value |
|---|---|
| systems | chain A + BIOMT-2 partner (chain B) of 2W8Q, each with NAD+ and SSA; WT 143,061 atoms, H180Y 143,570, P182L 142,813 |
| force field | amber14SB / TIP3P; GAFF 2.11 + AM1-BCC for NAD+ and SSA; Cys340 neutral thiol, Glu306 deprotonated |
| protocol | restrained NVT 100 ps, 8-stage restraint release 400 ps, then unrestrained NPT at 300 K, 4 fs with HMR |
| seed 1 | 12 ns production per variant (1,200 solute frames at 10 ps) |
| seed 2 | 5 ns production per variant (500 frames), re-equilibrated from the minimised structure with new velocities |
| speed | 66-67 ns/day on one Tesla T4, one job at a time |
| replica | one active site (A or B) in one seed: 4 replicas per variant |

Model provenance (from the parent session): protein frame 2W8Q (C340A + SSA); Cys340 SG from 2W8O; NAD+ transplanted from ALDH2 1O04;
Glu306 rotamer from ALDH2 Glu268. The nicotinamide position is MODELLED. SSA starts from its crystallographic pose.
The mutations are built in silico on the WT frame; there is no experimental structure of either variant.

### Deviations from the brief
- `scripts/06_run_md.py` was replaced by `scripts/06c_run_md_resumable.py` (same protocol and seeds). It writes an atomic checkpoint every 100 ps,
  resumes from it without re-equilibrating, and additionally writes one full-system frame (with solvent) every 2 ns.
- The VM was suspended several times. Only WT seed 1 was interrupted mid-production; it was continued twice from checkpoints (at 2.5 and 8.2 ns). All other runs are single uninterrupted parts. On every resume the old DCD is kept as a
  "part" truncated at the checkpoint step and a new part starts there; parts are merged at the end (`md/*/prod_s*.parts.json`).
  All merged trajectories have exactly the expected frame count (1,200 / 500 solute frames, 6 / 2 full frames); CA displacement across the
  WT joins (0.66 Å per 10 ps) equals the normal frame-to-frame value, so no frame is duplicated or lost.
- Seed 2 is 5 ns, not 12 ns, per variant (time budget). Only 3 ns of each seed-2 run lie after the 2-ns discard.
- Total wall time exceeded the ~20 h guide because of the suspensions.

## 2. Definitions

All statistics discard the first 2 ns of production (frames 0-198). Coordinates are re-imaged (partner chain and each ligand copy moved to the
periodic image nearest its own site) before any measurement. Site A = chain A catalytic residues with chain-A ligands; site B likewise.

- **NAC_S** (thiol attack geometry): Cys340 SG–SSA aldehyde C ≤ 3.6 Å and angle SG···C=O between 85° and 125°.
- **NAC_H** (hydride-transfer geometry): aldehyde H–NAD C4N ≤ 3.0 Å and angle C–H···C4N ≥ 120°.
- **NAC_both**: both in the same frame. These are geometric criteria for a neutral thiol and an aldehyde, i.e. a pre-reactive pose only.
- **oxyanion_hole**: aldehyde O within 3.5 Å of Cys340 N or Asn205 ND2.
- **bound** (pose-retention table): SG–aldehyde C ≤ 4.5 Å.
- d_COO_*: shortest SSA carboxylate O to Arg guanidinium N / Ser498 OG distance. d_p180/182_498to501: shortest heavy-atom distance from the
  partner subunit's residue 180/182 to this subunit's residues 498-501. ncont_*: number of heavy-atom pairs < 4.5 Å between residue 180/182 and the partner chain.
- RMSDs of nicotinamide / SSA: after superposition on the backbone of the active-site residues of the same subunit, relative to the minimised start.
- **Block SE**: standard error of the mean of non-overlapping block means; 2-ns blocks for seed 1 (5 blocks), 1-ns blocks for seed 2 (3 blocks).
- **Noise test (Table 2)**: delta = mean over the 4 variant replica means − mean over the 4 WT replica means. se_rep comes from the replica-to-replica
  scatter (site-to-site and seed-to-seed), se_blk from the block SEs. A difference "EXCEEDS noise" only if the replica ranges do not overlap
  and |delta| > 3 × max(se_rep, se_blk); "borderline" at 2-3 ×.

## 3. Main result

**No WT-vs-variant difference exceeds the noise for any measured quantity** (Table 2: 82 comparisons, all "within noise").

The dominant source of variance is one slow event per site: the aldehyde end of SSA swings away from Cys340 (SG–C from ~3.6 Å to 6-12 Å)
while the carboxylate stays anchored to Arg213/Arg334/Ser498 in every replica. It is essentially irreversible on this time scale, so each
replica contributes roughly one sample of it and block SEs inside a replica badly underestimate the true uncertainty.

Pose retention per replica (full production, nothing discarded):

| variant | seed | site | length (ns) | SG-Cald first 100 ps (Å) | SG-Cald last 1 ns (Å) | fraction bound (≤4.5 Å), all | same, after 2 ns | exit time (ns) | returned | NAC_both after 2 ns | carboxylate anchored after 2 ns |
|---|---|---|---|---|---|---|---|---|---|---|---|
| WT | 1 | A | 12 | 6.34 | 8.26 | 0.00 | 0.00 | <0.1 (left during equilibration) | no | 0.000 | 1.00 |
| WT | 1 | B | 12 | 6.23 | 11.04 | 0.00 | 0.00 | <0.1 (left during equilibration) | no | 0.000 | 0.99 |
| WT | 2 | A | 5 | 3.73 | 3.84 | 0.97 | 0.95 | never | - | 0.047 | 1.00 |
| WT | 2 | B | 5 | 3.47 | 5.69 | 0.59 | 0.32 | 3.0 | no | 0.007 | 1.00 |
| H180Y | 1 | A | 12 | 3.52 | 3.87 | 0.99 | 0.98 | never | - | 0.064 | 1.00 |
| H180Y | 1 | B | 12 | 4.24 | 3.55 | 0.97 | 1.00 | never | - | 0.106 | 1.00 |
| H180Y | 2 | A | 5 | 4.03 | 3.85 | 0.98 | 0.99 | never | - | 0.027 | 1.00 |
| H180Y | 2 | B | 5 | 4.08 | 7.51 | 0.21 | 0.00 | 1.2 | no | 0.000 | 1.00 |
| P182L | 1 | A | 12 | 3.49 | 6.21 | 0.26 | 0.12 | 2.9 | yes | 0.002 | 1.00 |
| P182L | 1 | B | 12 | 4.78 | 12.83 | 0.05 | 0.00 | 0.4 | yes | 0.000 | 1.00 |
| P182L | 2 | A | 5 | 3.91 | 9.30 | 0.49 | 0.18 | 2.6 | no | 0.003 | 1.00 |
| P182L | 2 | B | 5 | 4.09 | 10.47 | 0.10 | 0.00 | 0.6 | no | 0.000 | 1.00 |

Counts of replicas that keep the aldehyde at Cys340 to the end: WT 1 of 4, H180Y 3 of 4, P182L 0 of 4.

- With seed 1 alone, H180Y looked different from WT on several metrics (SG–aldehyde C 3.6 vs 8.2 Å, NAC_both 8 % vs 0 %). Seed 2 removed this:
  a WT site held the pose for 5 ns and an H180Y site lost it at 1.2 ns. The seed-1 "difference" was two WT sites leaving during equilibration.
- P182L lost the pose in all four replicas (at 0.4-2.9 ns). 0/4 vs 1/4 for WT is not a difference (Fisher exact p = 1.0); 0/4 vs 3/4 for H180Y
  gives p ≈ 0.14. The two sites of one dimer are also not independent. This is a hypothesis for longer sampling, not a finding.
- Quantities that do not depend on the aldehyde pose agree across variants (variant-mean differences ≤ 0.5 Å): carboxylate–Ser498 distance,
  partner 180/182 to 498-501 distances, backbone RMSD and RMSF of 170-190, 335-345 and 495-505. Cys340 SG is buried (SASA ≈ 0) in all.
  Cys340–Cys342 SG is 7.8-9.3 Å in all replicas, never near disulfide distance (H180Y mean +0.8 Å vs WT, ratio 2.3, ranges overlap).
  One individual carboxylate salt bridge is lost in one replica each (Arg213 in WT s1 B, Arg334 in H180Y s1 B) while the others hold.
- Cys340 SG is 7.6-10 Å from the Glu306 carboxylate in every replica, i.e. Glu306 (in the ALDH2-Glu268-derived rotamer, with NAD+ bound)
  is not positioned to deprotonate Cys340 directly in any of these models. This is the same for WT and variants.
- Cys340 chi1 is g+ in most replicas; WT seed 1 site A stayed trans for 12 ns and H180Y seed 2 has one site mostly g−. Rotamer state is
  a per-replica property here, not a per-variant one.

## 4. What these data can and cannot support

Supported:
- In this model the SSA carboxylate anchor (Arg213/Arg334/Ser498) is stable for all three variants, and the local structure around the partner
  subunit's residue 180/182 and the 498-501 region is not measurably changed by H180Y or P182L within 5-12 ns.
- The pre-reactive aldehyde pose next to a neutral Cys340 thiol is marginally stable in the force-field model for every variant, including WT.
- The NAC populations (0-11 % per replica) are conditional on the pose being retained and are not variant-specific.

Not supported:
- Any claim that H180Y or P182L changes substrate accessibility, pre-organisation or the reaction barrier. The sampling (4 replicas, 5-12 ns,
  two of them per trajectory sharing one dimer) cannot resolve it.
- Any statement about slow allosteric coupling, tetramer/oligomer stability, folding or expression defects. The model is a dimer, built on the WT
  backbone, simulated for 12 ns; such effects act on µs-and-longer time scales and may involve the tetramer interface that is absent here.
- Turnover. Proximity of the aldehyde to Cys340 SG or to C4N is geometry only. The thiol is neutral, no bond can form in this force field,
  and the nicotinamide pose is modelled.
- Absolute pose stability. Loss of the aldehyde pose may be a force-field artefact (GAFF/AM1-BCC aldehyde, neutral thiol instead of thiolate,
  transplanted NAD+), so even the WT behaviour should not be read as experimental fact.

Consequence for the QM-cluster work: snapshots differ far more by "pose retained vs lost" than by variant. Barriers computed on these frames
should be compared between snapshots of the same pose class; the pose class of each snapshot is in `snapshots/index.csv` (SG–aldehyde C columns).

## 5. Snapshots and trajectories

- `snapshots/{VAR}_s1_fNNNN.pdb`: 6 solute snapshots per variant (18 total) at production frames 199, 399, 599, 799, 999, 1199 (0-based;
  2, 4, 6, 8, 10, 12 ns). Full solute, atom order identical to `traj/{VAR}_solute.pdb`.
- `snapshots/{VAR}_s1_fNNNN_wat.pdb`: 6 additional snapshots per variant at 1.5, 3.5, ... 11.5 ns (solute frame index 149, 349, ...) from the
  full-system frames, with waters within reach of the two active sites kept, for `scripts/07_carve.py` models that need explicit water.
  The 1.5-ns one precedes the 2-ns discard.
- `snapshots/index.csv`: frame index, time, water count and SG–aldehyde C distance per site for each file.
- `traj/{VAR}_s{1,2}_100ps.dcd` + `traj/{VAR}_solute.pdb`: re-imaged solute trajectories at 100 ps per frame (120 and 50 frames).

## 6. Failures and caveats
- Original `06_run_md.py` runs were lost to VM suspension (1-ns checkpoint interval); replaced as described. No trajectory data in the deliverable come from them.
- Seed 2 is shorter than seed 1 (5 vs 12 ns).
- WT seed 1: both sites had already lost the aldehyde pose by the end of equilibration, so WT seed-1 snapshots are all "pose lost".
- RMSF has no block SE (single value per replica).

## Table 1. Per-replica values: mean ± SD [block SE]

Columns are variant / seed / site. Seed 1: 2-12 ns, 2-ns blocks (n=5). Seed 2: 2-5 ns, 1-ns blocks (n=3). RMSF rows are single values (Å).

| metric | WT s1 A | WT s1 B | WT s2 A | WT s2 B | H180Y s1 A | H180Y s1 B | H180Y s2 A | H180Y s2 B | P182L s1 A | P182L s1 B | P182L s2 A | P182L s2 B |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d_SG_Cald | 7.02 ± 1.11 [0.36] | 9.46 ± 1.76 [0.70] | 3.82 ± 0.34 [0.01] | 5.24 ± 1.03 [0.61] | 3.65 ± 0.33 [0.09] | 3.57 ± 0.26 [0.02] | 3.79 ± 0.29 [0.03] | 7.02 ± 0.72 [0.34] | 5.77 ± 0.90 [0.29] | 10.12 ± 1.57 [0.69] | 8.08 ± 2.20 [1.18] | 10.42 ± 0.42 [0.03] |
| d_Cald_C4N | 4.26 ± 0.56 [0.18] | 7.14 ± 1.38 [0.49] | 3.70 ± 0.26 [0.02] | 3.62 ± 0.29 [0.00] | 3.81 ± 0.28 [0.04] | 4.00 ± 0.35 [0.06] | 3.73 ± 0.22 [0.03] | 4.71 ± 0.81 [0.46] | 3.94 ± 0.46 [0.07] | 7.47 ± 1.47 [0.62] | 6.24 ± 1.41 [0.75] | 6.63 ± 0.45 [0.08] |
| d_Hald_C4N | 4.54 ± 0.90 [0.26] | 7.59 ± 1.55 [0.43] | 3.36 ± 0.45 [0.03] | 3.55 ± 0.50 [0.04] | 3.29 ± 0.36 [0.04] | 3.37 ± 0.51 [0.06] | 3.37 ± 0.38 [0.07] | 4.70 ± 1.02 [0.55] | 4.27 ± 0.78 [0.14] | 7.87 ± 1.51 [0.59] | 6.67 ± 1.76 [0.92] | 7.43 ± 0.58 [0.12] |
| d_SG_C4N | 5.08 ± 0.45 [0.13] | 4.43 ± 0.48 [0.11] | 3.51 ± 0.20 [0.01] | 4.28 ± 0.54 [0.30] | 3.61 ± 0.25 [0.04] | 3.54 ± 0.21 [0.02] | 3.44 ± 0.19 [0.02] | 4.57 ± 0.38 [0.07] | 4.43 ± 0.51 [0.14] | 5.12 ± 0.37 [0.06] | 4.39 ± 0.57 [0.28] | 5.50 ± 0.36 [0.04] |
| ang_SG_Cald_O | 52.24 ± 14.78 [1.66] | 84.32 ± 28.76 [7.01] | 73.62 ± 15.69 [1.29] | 64.07 ± 18.59 [5.42] | 77.37 ± 11.91 [0.63] | 78.91 ± 12.18 [0.74] | 76.12 ± 10.96 [1.47] | 53.06 ± 24.47 [10.44] | 57.25 ± 14.97 [2.34] | 105.88 ± 27.49 [6.30] | 123.10 ± 26.08 [10.95] | 121.21 ± 10.80 [1.58] |
| ang_Cald_Hald_C4N | 67.13 ± 26.98 [4.78] | 58.80 ± 36.31 [7.99] | 101.91 ± 24.34 [1.84] | 85.67 ± 19.96 [2.39] | 112.04 ± 21.00 [3.05] | 120.29 ± 22.74 [1.88] | 102.35 ± 22.68 [5.71] | 83.73 ± 21.08 [6.16] | 64.08 ± 25.04 [4.48] | 62.49 ± 29.38 [4.58] | 61.46 ± 24.18 [9.05] | 39.31 ± 15.28 [2.66] |
| NAC_S | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.07 ± 0.26 [0.02] | 0.01 ± 0.11 [0.01] | 0.16 ± 0.37 [0.03] | 0.23 ± 0.42 [0.02] | 0.07 ± 0.25 [0.02] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.07 [0.01] | 0.00 ± 0.00 [0.00] | 0.01 ± 0.10 [0.01] | 0.00 ± 0.00 [0.00] |
| NAC_H | 0.01 ± 0.08 [0.00] | 0.00 ± 0.00 [0.00] | 0.14 ± 0.35 [0.03] | 0.03 ± 0.18 [0.02] | 0.16 ± 0.37 [0.03] | 0.20 ± 0.40 [0.03] | 0.14 ± 0.35 [0.04] | 0.00 ± 0.00 [0.00] | 0.01 ± 0.09 [0.00] | 0.00 ± 0.00 [0.00] | 0.02 ± 0.13 [0.02] | 0.00 ± 0.00 [0.00] |
| NAC_both | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.05 ± 0.21 [0.02] | 0.01 ± 0.08 [0.01] | 0.06 ± 0.24 [0.01] | 0.11 ± 0.31 [0.02] | 0.03 ± 0.16 [0.01] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.04 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.06 [0.00] | 0.00 ± 0.00 [0.00] |
| d_SG_Glu306O | 9.07 ± 0.41 [0.10] | 9.62 ± 0.57 [0.11] | 7.85 ± 0.23 [0.02] | 8.45 ± 0.68 [0.38] | 7.55 ± 0.30 [0.05] | 8.03 ± 0.27 [0.03] | 7.91 ± 0.25 [0.03] | 10.18 ± 0.69 [0.35] | 8.82 ± 0.40 [0.07] | 9.72 ± 0.46 [0.09] | 8.99 ± 0.61 [0.31] | 9.83 ± 0.44 [0.03] |
| d_Oald_Cys340N | 3.98 ± 0.90 [0.30] | 9.88 ± 1.89 [0.73] | 3.36 ± 0.48 [0.02] | 4.54 ± 0.95 [0.57] | 3.27 ± 0.35 [0.09] | 3.06 ± 0.24 [0.04] | 3.38 ± 0.32 [0.03] | 5.39 ± 0.46 [0.06] | 5.24 ± 0.72 [0.25] | 10.34 ± 1.48 [0.65] | 8.97 ± 2.76 [1.39] | 9.12 ± 0.37 [0.03] |
| d_Oald_Asn205ND2 | 5.88 ± 0.74 [0.13] | 9.28 ± 1.92 [0.66] | 4.56 ± 0.39 [0.04] | 5.04 ± 0.53 [0.17] | 4.88 ± 0.42 [0.05] | 4.73 ± 0.43 [0.08] | 4.67 ± 0.65 [0.20] | 6.19 ± 0.90 [0.48] | 6.04 ± 0.73 [0.17] | 8.77 ± 1.06 [0.36] | 8.48 ± 1.93 [0.95] | 9.29 ± 0.34 [0.01] |
| oxyanion_hole | 0.44 ± 0.50 [0.16] | 0.00 ± 0.05 [0.00] | 0.69 ± 0.46 [0.02] | 0.26 ± 0.44 [0.26] | 0.77 ± 0.42 [0.09] | 0.94 ± 0.23 [0.03] | 0.71 ± 0.45 [0.04] | 0.00 ± 0.00 [0.00] | 0.08 ± 0.27 [0.07] | 0.00 ± 0.00 [0.00] | 0.13 ± 0.34 [0.13] | 0.00 ± 0.00 [0.00] |
| d_COO_Arg213 | 2.76 ± 0.09 [0.00] | 6.57 ± 1.16 [0.44] | 2.77 ± 0.09 [0.00] | 5.32 ± 0.26 [0.03] | 2.80 ± 0.11 [0.02] | 2.76 ± 0.09 [0.01] | 2.76 ± 0.08 [0.00] | 2.75 ± 0.08 [0.01] | 2.80 ± 0.22 [0.02] | 2.98 ± 0.57 [0.11] | 2.78 ± 0.12 [0.01] | 2.78 ± 0.09 [0.00] |
| d_COO_Arg334 | 2.85 ± 0.31 [0.07] | 2.82 ± 0.27 [0.04] | 2.80 ± 0.09 [0.00] | 2.82 ± 0.13 [0.02] | 2.82 ± 0.18 [0.01] | 7.05 ± 3.20 [1.46] | 2.81 ± 0.10 [0.00] | 4.17 ± 1.31 [0.76] | 3.11 ± 0.75 [0.19] | 3.25 ± 0.87 [0.16] | 2.77 ± 0.09 [0.01] | 2.79 ± 0.09 [0.01] |
| d_COO_Ser498OG | 2.70 ± 0.17 [0.01] | 3.09 ± 0.74 [0.15] | 2.72 ± 0.19 [0.01] | 2.69 ± 0.13 [0.01] | 2.66 ± 0.12 [0.01] | 2.70 ± 0.19 [0.01] | 2.66 ± 0.12 [0.01] | 3.28 ± 0.70 [0.30] | 3.29 ± 0.64 [0.18] | 3.12 ± 0.93 [0.31] | 2.68 ± 0.12 [0.01] | 2.65 ± 0.11 [0.01] |
| d_SG340_SG342 | 9.30 ± 0.41 [0.15] | 7.83 ± 0.42 [0.13] | 7.79 ± 0.21 [0.02] | 8.38 ± 0.46 [0.26] | 9.05 ± 0.59 [0.25] | 9.00 ± 0.63 [0.30] | 9.34 ± 0.16 [0.01] | 9.16 ± 0.35 [0.12] | 8.47 ± 0.35 [0.05] | 8.24 ± 0.32 [0.05] | 8.63 ± 0.45 [0.22] | 9.12 ± 0.25 [0.03] |
| Cys340_chi1_gminus | 0.07 ± 0.26 [0.07] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.76 ± 0.43 [0.24] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] |
| Cys340_chi1_gplus | 0.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 0.24 ± 0.43 [0.24] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 1.00 ± 0.00 [0.00] | 0.01 ± 0.11 [0.01] |
| rmsd_nicotinamide | 1.66 ± 0.36 [0.09] | 1.98 ± 0.36 [0.08] | 1.06 ± 0.19 [0.02] | 1.05 ± 0.28 [0.11] | 0.96 ± 0.23 [0.03] | 1.51 ± 0.24 [0.02] | 1.01 ± 0.19 [0.03] | 2.23 ± 0.34 [0.16] | 0.83 ± 0.21 [0.02] | 1.80 ± 0.30 [0.10] | 1.66 ± 0.46 [0.25] | 1.61 ± 0.23 [0.03] |
| rmsd_NAD_heavy | 1.28 ± 0.21 [0.03] | 1.44 ± 0.25 [0.05] | 1.12 ± 0.14 [0.02] | 1.00 ± 0.15 [0.01] | 1.07 ± 0.20 [0.05] | 1.32 ± 0.14 [0.02] | 1.14 ± 0.14 [0.02] | 1.59 ± 0.21 [0.08] | 1.00 ± 0.15 [0.02] | 1.33 ± 0.19 [0.06] | 1.35 ± 0.30 [0.15] | 1.25 ± 0.17 [0.02] |
| rmsd_SSA | 1.72 ± 0.16 [0.04] | 3.19 ± 0.82 [0.32] | 1.40 ± 0.21 [0.02] | 1.31 ± 0.25 [0.06] | 1.24 ± 0.27 [0.10] | 1.54 ± 0.16 [0.02] | 1.45 ± 0.18 [0.03] | 1.89 ± 0.40 [0.19] | 1.34 ± 0.26 [0.08] | 3.15 ± 0.84 [0.36] | 2.51 ± 0.62 [0.30] | 2.96 ± 0.18 [0.02] |
| rmsd_site_bb | 0.86 ± 0.09 [0.03] | 0.91 ± 0.08 [0.02] | 0.69 ± 0.05 [0.01] | 0.78 ± 0.05 [0.03] | 0.84 ± 0.10 [0.04] | 0.99 ± 0.09 [0.03] | 0.63 ± 0.04 [0.01] | 0.99 ± 0.07 [0.03] | 0.70 ± 0.05 [0.01] | 1.01 ± 0.09 [0.03] | 0.88 ± 0.08 [0.04] | 0.89 ± 0.06 [0.01] |
| sasa_SG340 | 0.11 ± 0.28 [0.04] | 0.03 ± 0.17 [0.02] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.03 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.00 ± 0.00 [0.00] | 0.13 ± 0.32 [0.06] | 0.00 ± 0.02 [0.00] | 0.01 ± 0.06 [0.00] | 0.00 ± 0.04 [0.00] | 0.03 ± 0.14 [0.00] |
| sasa_SSA | 0.03 ± 0.13 [0.01] | 14.24 ± 8.75 [3.18] | 0.12 ± 0.51 [0.11] | 0.08 ± 0.27 [0.02] | 0.02 ± 0.12 [0.01] | 3.08 ± 2.99 [1.12] | 0.00 ± 0.05 [0.00] | 0.64 ± 0.96 [0.27] | 0.67 ± 1.02 [0.23] | 7.05 ± 4.96 [1.44] | 0.06 ± 0.22 [0.03] | 0.45 ± 0.55 [0.03] |
| d_p180_498to501 | 4.74 ± 0.69 [0.02] | 4.03 ± 0.63 [0.12] | 4.31 ± 0.67 [0.12] | 3.86 ± 0.53 [0.12] | 3.89 ± 0.40 [0.08] | 4.12 ± 0.54 [0.14] | 4.13 ± 0.36 [0.01] | 4.03 ± 0.39 [0.06] | 3.93 ± 0.46 [0.05] | 4.15 ± 0.46 [0.02] | 3.94 ± 0.40 [0.04] | 3.97 ± 0.62 [0.20] |
| d_p182_498to501 | 4.01 ± 0.50 [0.03] | 4.27 ± 0.91 [0.11] | 3.92 ± 0.52 [0.03] | 3.85 ± 0.63 [0.14] | 4.05 ± 0.69 [0.16] | 3.91 ± 0.55 [0.09] | 3.87 ± 0.45 [0.05] | 4.94 ± 0.95 [0.15] | 4.32 ± 0.66 [0.08] | 4.19 ± 0.80 [0.19] | 4.16 ± 0.88 [0.25] | 5.21 ± 0.78 [0.18] |
| dCA_p180_501 | 8.13 ± 0.42 [0.03] | 8.15 ± 0.73 [0.13] | 8.16 ± 0.39 [0.06] | 7.75 ± 0.59 [0.24] | 8.10 ± 0.37 [0.03] | 8.09 ± 0.38 [0.05] | 8.25 ± 0.34 [0.01] | 8.14 ± 0.43 [0.09] | 8.05 ± 0.33 [0.03] | 8.19 ± 0.42 [0.06] | 7.99 ± 0.38 [0.03] | 7.70 ± 0.70 [0.16] |
| dCA_p182_501 | 9.06 ± 0.52 [0.04] | 9.77 ± 1.14 [0.23] | 9.32 ± 0.53 [0.10] | 9.51 ± 0.71 [0.14] | 10.05 ± 0.67 [0.14] | 8.83 ± 0.66 [0.13] | 9.36 ± 0.53 [0.06] | 10.30 ± 0.84 [0.16] | 9.36 ± 0.54 [0.03] | 9.25 ± 0.89 [0.25] | 8.43 ± 0.75 [0.29] | 9.95 ± 0.80 [0.13] |
| d_p180sc_SSAcoo | 19.62 ± 0.57 [0.06] | 18.10 ± 1.39 [0.25] | 19.72 ± 0.55 [0.06] | 18.98 ± 1.14 [0.50] | 18.86 ± 0.83 [0.26] | 19.41 ± 0.55 [0.10] | 19.45 ± 0.46 [0.04] | 18.25 ± 0.73 [0.32] | 19.36 ± 0.57 [0.09] | 18.90 ± 0.83 [0.30] | 19.21 ± 0.55 [0.09] | 17.74 ± 1.13 [0.48] |
| d_p180_SG340 | 24.71 ± 0.63 [0.08] | 23.59 ± 1.14 [0.20] | 21.66 ± 0.69 [0.10] | 22.42 ± 2.13 [1.29] | 20.60 ± 0.61 [0.12] | 21.20 ± 0.60 [0.15] | 21.04 ± 0.46 [0.01] | 24.30 ± 0.88 [0.38] | 23.43 ± 0.86 [0.18] | 24.61 ± 0.67 [0.12] | 23.33 ± 1.18 [0.58] | 24.09 ± 0.93 [0.42] |
| rmsd_bb | 1.11 ± 0.09 [0.03] | 1.16 ± 0.09 [0.03] | 1.15 ± 0.08 [0.03] | 1.00 ± 0.07 [0.03] | 1.15 ± 0.10 [0.04] | 1.21 ± 0.09 [0.02] | 1.08 ± 0.05 [0.02] | 1.18 ± 0.09 [0.03] | 1.09 ± 0.08 [0.03] | 1.12 ± 0.08 [0.03] | 1.04 ± 0.08 [0.03] | 1.04 ± 0.07 [0.01] |
| rmsd_bb_170_190 | 1.83 ± 0.36 [0.04] | 1.69 ± 0.30 [0.03] | 1.72 ± 0.23 [0.02] | 1.31 ± 0.23 [0.04] | 1.49 ± 0.22 [0.04] | 1.71 ± 0.34 [0.10] | 1.60 ± 0.35 [0.16] | 1.60 ± 0.27 [0.04] | 1.65 ± 0.30 [0.07] | 1.56 ± 0.30 [0.08] | 1.56 ± 0.30 [0.13] | 1.38 ± 0.24 [0.03] |
| rmsd_bb_335_345 | 0.90 ± 0.09 [0.01] | 1.25 ± 0.11 [0.02] | 0.58 ± 0.09 [0.01] | 0.85 ± 0.09 [0.01] | 0.89 ± 0.12 [0.02] | 0.90 ± 0.11 [0.03] | 0.54 ± 0.08 [0.02] | 0.81 ± 0.08 [0.00] | 0.86 ± 0.13 [0.03] | 1.26 ± 0.10 [0.02] | 0.97 ± 0.11 [0.04] | 0.85 ± 0.09 [0.00] |
| ncont_180_partner | 2.48 ± 2.44 [0.53] | 0.71 ± 1.17 [0.05] | 3.44 ± 3.42 [1.20] | 1.38 ± 1.42 [0.17] | 1.41 ± 1.11 [0.17] | 2.41 ± 1.48 [0.21] | 2.19 ± 1.41 [0.19] | 1.42 ± 1.05 [0.10] | 2.08 ± 1.56 [0.16] | 2.10 ± 1.36 [0.11] | 3.22 ± 3.58 [1.25] | 1.98 ± 1.43 [0.03] |
| ncont_182_partner | 3.38 ± 3.20 [0.29] | 2.89 ± 1.98 [0.08] | 3.24 ± 2.56 [0.08] | 3.01 ± 2.19 [0.32] | 4.15 ± 2.71 [0.45] | 1.62 ± 1.36 [0.15] | 0.74 ± 1.25 [0.09] | 2.54 ± 1.67 [0.08] | 3.34 ± 6.15 [1.99] | 1.25 ± 1.78 [0.15] | 0.16 ± 0.49 [0.07] | 4.15 ± 6.28 [2.41] |
| rmsf_CA_all | 0.60 | 0.62 | 0.55 | 0.54 | 0.63 | 0.59 | 0.53 | 0.54 | 0.59 | 0.59 | 0.54 | 0.52 |
| rmsf_CA_170_190 | 0.99 | 0.81 | 0.86 | 0.79 | 0.85 | 0.92 | 0.89 | 0.77 | 0.95 | 0.86 | 0.87 | 0.81 |
| rmsf_CA_335_345 | 0.44 | 0.52 | 0.38 | 0.56 | 0.53 | 0.49 | 0.35 | 0.44 | 0.51 | 0.49 | 0.48 | 0.38 |
| rmsf_CA_495_505 | 0.46 | 0.63 | 0.43 | 0.48 | 0.50 | 0.46 | 0.41 | 0.52 | 0.48 | 0.56 | 0.44 | 0.54 |

## Table 1b. Whole-dimer backbone RMSD (Å): mean ± SD [block SE]

| variant | seed | rmsd_bb_dimer |
|---|---|---|
| H180Y | 1 | 1.36 ± 0.14 [0.05] |
| H180Y | 2 | 1.25 ± 0.09 [0.02] |
| P182L | 1 | 1.20 ± 0.08 [0.02] |
| P182L | 2 | 1.15 ± 0.08 [0.01] |
| WT | 1 | 1.30 ± 0.12 [0.04] |
| WT | 2 | 1.16 ± 0.07 [0.02] |

## Table 2. WT vs variant (replica = site x seed)

delta = variant mean of replica means - WT mean of replica means. se_rep = SE of delta from the replica-to-replica scatter (site-to-site and seed-to-seed); se_blk = SE from within-replica block averaging. ratio = |delta| / max(se_rep, se_blk). "EXCEEDS noise": replica ranges do not overlap AND ratio > 3; "borderline": ranges do not overlap and ratio 2-3.

| metric | variant | WT mean (min..max) | variant mean (min..max) | delta | se_rep | se_blk | ratio | verdict |
|---|---|---|---|---|---|---|---|---|
| d_SG_Cald | H180Y | 6.38 (3.82..9.46) | 4.51 (3.57..7.02) | -1.88 | 1.48 | 0.26 | 1.3 | within noise |
| d_SG_Cald | P182L | 6.38 (3.82..9.46) | 8.60 (5.77..10.42) | +2.21 | 1.62 | 0.43 | 1.4 | within noise |
| d_Cald_C4N | H180Y | 4.68 (3.62..7.14) | 4.06 (3.73..4.71) | -0.62 | 0.86 | 0.18 | 0.7 | within noise |
| d_Cald_C4N | P182L | 4.68 (3.62..7.14) | 6.07 (3.94..7.47) | +1.39 | 1.12 | 0.28 | 1.2 | within noise |
| d_Hald_C4N | H180Y | 4.76 (3.36..7.59) | 3.68 (3.29..4.70) | -1.08 | 1.04 | 0.19 | 1.0 | within noise |
| d_Hald_C4N | P182L | 4.76 (3.36..7.59) | 6.56 (4.27..7.87) | +1.80 | 1.27 | 0.31 | 1.4 | within noise |
| d_SG_C4N | H180Y | 4.33 (3.51..5.08) | 3.79 (3.44..4.57) | -0.54 | 0.42 | 0.09 | 1.3 | within noise |
| d_SG_C4N | P182L | 4.33 (3.51..5.08) | 4.86 (4.39..5.50) | +0.53 | 0.42 | 0.12 | 1.3 | within noise |
| ang_SG_Cald_O | H180Y | 68.56 (52.24..84.32) | 71.37 (53.06..78.91) | +2.80 | 9.18 | 3.49 | 0.3 | within noise |
| ang_SG_Cald_O | P182L | 68.56 (52.24..84.32) | 101.86 (57.25..123.10) | +33.30 | 16.81 | 3.96 | 2.0 | within noise |
| ang_Cald_Hald_C4N | H180Y | 78.38 (58.80..101.91) | 104.60 (83.73..120.29) | +26.23 | 12.45 | 3.35 | 2.1 | within noise |
| ang_Cald_Hald_C4N | P182L | 78.38 (58.80..101.91) | 56.84 (39.31..64.08) | -21.54 | 11.29 | 3.76 | 1.9 | within noise |
| NAC_S | H180Y | 0.02 (0.00..0.07) | 0.11 (0.00..0.23) | +0.09 | 0.05 | 0.01 | 1.7 | within noise |
| NAC_S | P182L | 0.02 (0.00..0.07) | 0.00 (0.00..0.01) | -0.02 | 0.02 | 0.01 | 1.0 | within noise |
| NAC_H | H180Y | 0.04 (0.00..0.14) | 0.12 (0.00..0.20) | +0.08 | 0.05 | 0.02 | 1.5 | within noise |
| NAC_H | P182L | 0.04 (0.00..0.14) | 0.01 (0.00..0.02) | -0.04 | 0.03 | 0.01 | 1.2 | within noise |
| NAC_both | H180Y | 0.01 (0.00..0.05) | 0.05 (0.00..0.11) | +0.04 | 0.03 | 0.01 | 1.4 | within noise |
| NAC_both | P182L | 0.01 (0.00..0.05) | 0.00 (0.00..0.00) | -0.01 | 0.01 | 0.00 | 1.1 | within noise |
| d_SG_Glu306O | H180Y | 8.75 (7.85..9.62) | 8.42 (7.55..10.18) | -0.33 | 0.71 | 0.14 | 0.5 | within noise |
| d_SG_Glu306O | P182L | 8.75 (7.85..9.62) | 9.34 (8.82..9.83) | +0.59 | 0.46 | 0.13 | 1.3 | within noise |
| d_Oald_Cys340N | H180Y | 5.44 (3.36..9.88) | 3.77 (3.06..5.39) | -1.67 | 1.59 | 0.24 | 1.0 | within noise |
| d_Oald_Cys340N | P182L | 5.44 (3.36..9.88) | 8.42 (5.24..10.34) | +2.98 | 1.86 | 0.46 | 1.6 | within noise |
| d_Oald_Asn205ND2 | H180Y | 6.19 (4.56..9.28) | 5.12 (4.67..6.19) | -1.07 | 1.13 | 0.22 | 1.0 | within noise |
| d_Oald_Asn205ND2 | P182L | 6.19 (4.56..9.28) | 8.14 (6.04..9.29) | +1.95 | 1.29 | 0.31 | 1.5 | within noise |
| oxyanion_hole | H180Y | 0.35 (0.00..0.69) | 0.61 (0.00..0.94) | +0.26 | 0.25 | 0.08 | 1.0 | within noise |
| oxyanion_hole | P182L | 0.35 (0.00..0.69) | 0.05 (0.00..0.13) | -0.30 | 0.15 | 0.08 | 2.0 | within noise |
| d_COO_Arg213 | H180Y | 4.36 (2.76..6.57) | 2.77 (2.75..2.80) | -1.59 | 0.95 | 0.11 | 1.7 | within noise |
| d_COO_Arg213 | P182L | 4.36 (2.76..6.57) | 2.84 (2.78..2.98) | -1.52 | 0.95 | 0.11 | 1.6 | within noise |
| d_COO_Arg334 | H180Y | 2.82 (2.80..2.85) | 4.22 (2.81..7.05) | +1.39 | 1.00 | 0.41 | 1.4 | within noise |
| d_COO_Arg334 | P182L | 2.82 (2.80..2.85) | 2.98 (2.77..3.25) | +0.16 | 0.12 | 0.06 | 1.3 | within noise |
| d_COO_Ser498OG | H180Y | 2.80 (2.69..3.09) | 2.82 (2.66..3.28) | +0.02 | 0.18 | 0.08 | 0.1 | within noise |
| d_COO_Ser498OG | P182L | 2.80 (2.69..3.09) | 2.94 (2.65..3.29) | +0.14 | 0.19 | 0.10 | 0.7 | within noise |
| d_SG340_SG342 | H180Y | 8.32 (7.79..9.30) | 9.14 (9.00..9.34) | +0.81 | 0.36 | 0.13 | 2.3 | within noise |
| d_SG340_SG342 | P182L | 8.32 (7.79..9.30) | 8.61 (8.24..9.12) | +0.29 | 0.40 | 0.10 | 0.7 | within noise |
| Cys340_chi1_gminus | H180Y | 0.02 (0.00..0.07) | 0.19 (0.00..0.76) | +0.17 | 0.19 | 0.06 | 0.9 | within noise |
| Cys340_chi1_gminus | P182L | 0.02 (0.00..0.07) | 0.00 (0.00..0.00) | -0.02 | 0.02 | 0.02 | 1.0 | within noise |
| Cys340_chi1_gplus | H180Y | 0.75 (0.00..1.00) | 0.81 (0.24..1.00) | +0.06 | 0.31 | 0.06 | 0.2 | within noise |
| Cys340_chi1_gplus | P182L | 0.75 (0.00..1.00) | 0.75 (0.01..1.00) | +0.00 | 0.35 | 0.00 | 0.0 | within noise |
| rmsd_nicotinamide | H180Y | 1.44 (1.05..1.98) | 1.43 (0.96..2.23) | -0.01 | 0.38 | 0.06 | 0.0 | within noise |
| rmsd_nicotinamide | P182L | 1.44 (1.05..1.98) | 1.48 (0.83..1.80) | +0.04 | 0.32 | 0.08 | 0.1 | within noise |
| rmsd_NAD_heavy | H180Y | 1.21 (1.00..1.44) | 1.28 (1.07..1.59) | +0.07 | 0.15 | 0.03 | 0.5 | within noise |
| rmsd_NAD_heavy | P182L | 1.21 (1.00..1.44) | 1.23 (1.00..1.35) | +0.02 | 0.13 | 0.04 | 0.2 | within noise |
| rmsd_SSA | H180Y | 1.91 (1.31..3.19) | 1.53 (1.24..1.89) | -0.38 | 0.46 | 0.10 | 0.8 | within noise |
| rmsd_SSA | P182L | 1.91 (1.31..3.19) | 2.49 (1.34..3.15) | +0.59 | 0.60 | 0.14 | 1.0 | within noise |
| rmsd_site_bb | H180Y | 0.81 (0.69..0.91) | 0.86 (0.63..0.99) | +0.05 | 0.10 | 0.02 | 0.6 | within noise |
| rmsd_site_bb | P182L | 0.81 (0.69..0.91) | 0.87 (0.70..1.01) | +0.06 | 0.08 | 0.02 | 0.8 | within noise |
| sasa_SG340 | H180Y | 0.04 (0.00..0.11) | 0.03 (0.00..0.13) | -0.00 | 0.04 | 0.02 | 0.1 | within noise |
| sasa_SG340 | P182L | 0.04 (0.00..0.11) | 0.01 (0.00..0.03) | -0.03 | 0.03 | 0.01 | 0.9 | within noise |
| sasa_SSA | H180Y | 3.62 (0.03..14.24) | 0.94 (0.00..3.08) | -2.68 | 3.62 | 0.85 | 0.7 | within noise |
| sasa_SSA | P182L | 3.62 (0.03..14.24) | 2.06 (0.06..7.05) | -1.56 | 3.91 | 0.87 | 0.4 | within noise |
| d_p180_498to501 | H180Y | 4.23 (3.86..4.74) | 4.04 (3.89..4.13) | -0.19 | 0.20 | 0.07 | 1.0 | within noise |
| d_p180_498to501 | P182L | 4.23 (3.86..4.74) | 3.99 (3.93..4.15) | -0.24 | 0.20 | 0.07 | 1.2 | within noise |
| d_p182_498to501 | H180Y | 4.01 (3.85..4.27) | 4.20 (3.87..4.94) | +0.18 | 0.27 | 0.08 | 0.7 | within noise |
| d_p182_498to501 | P182L | 4.01 (3.85..4.27) | 4.47 (4.16..5.21) | +0.46 | 0.27 | 0.10 | 1.7 | within noise |
| dCA_p180_501 | H180Y | 8.05 (7.75..8.16) | 8.14 (8.09..8.25) | +0.10 | 0.11 | 0.07 | 0.9 | within noise |
| dCA_p180_501 | P182L | 8.05 (7.75..8.16) | 7.98 (7.70..8.19) | -0.06 | 0.14 | 0.08 | 0.5 | within noise |
| dCA_p182_501 | H180Y | 9.41 (9.06..9.77) | 9.63 (8.83..10.30) | +0.22 | 0.37 | 0.10 | 0.6 | within noise |
| dCA_p182_501 | P182L | 9.41 (9.06..9.77) | 9.25 (8.43..9.95) | -0.17 | 0.35 | 0.12 | 0.5 | within noise |
| d_p180sc_SSAcoo | H180Y | 19.11 (18.10..19.72) | 18.99 (18.25..19.45) | -0.11 | 0.47 | 0.18 | 0.2 | within noise |
| d_p180sc_SSAcoo | P182L | 19.11 (18.10..19.72) | 18.80 (17.74..19.36) | -0.30 | 0.52 | 0.20 | 0.6 | within noise |
| d_p180_SG340 | H180Y | 23.10 (21.66..24.71) | 21.78 (20.60..24.30) | -1.31 | 1.08 | 0.34 | 1.2 | within noise |
| d_p180_SG340 | P182L | 23.10 (21.66..24.71) | 23.87 (23.33..24.61) | +0.77 | 0.73 | 0.38 | 1.0 | within noise |
| rmsd_bb | H180Y | 1.10 (1.00..1.16) | 1.15 (1.08..1.21) | +0.05 | 0.05 | 0.02 | 1.1 | within noise |
| rmsd_bb | P182L | 1.10 (1.00..1.16) | 1.07 (1.04..1.12) | -0.03 | 0.04 | 0.02 | 0.7 | within noise |
| rmsd_bb_170_190 | H180Y | 1.64 (1.31..1.83) | 1.60 (1.49..1.71) | -0.04 | 0.12 | 0.05 | 0.3 | within noise |
| rmsd_bb_170_190 | P182L | 1.64 (1.31..1.83) | 1.53 (1.38..1.65) | -0.11 | 0.13 | 0.05 | 0.8 | within noise |
| rmsd_bb_335_345 | H180Y | 0.89 (0.58..1.25) | 0.78 (0.54..0.90) | -0.11 | 0.16 | 0.01 | 0.7 | within noise |
| rmsd_bb_335_345 | P182L | 0.89 (0.58..1.25) | 0.98 (0.85..1.26) | +0.09 | 0.17 | 0.02 | 0.5 | within noise |
| ncont_180_partner | H180Y | 2.00 (0.71..3.44) | 1.86 (1.41..2.41) | -0.15 | 0.65 | 0.34 | 0.2 | within noise |
| ncont_180_partner | P182L | 2.00 (0.71..3.44) | 2.35 (1.98..3.22) | +0.34 | 0.67 | 0.46 | 0.5 | within noise |
| ncont_182_partner | H180Y | 3.13 (2.89..3.38) | 2.26 (0.74..4.15) | -0.87 | 0.74 | 0.17 | 1.2 | within noise |
| ncont_182_partner | P182L | 3.13 (2.89..3.38) | 2.23 (0.16..4.15) | -0.90 | 0.93 | 0.79 | 1.0 | within noise |
| rmsd_bb_dimer | H180Y | 1.23 (1.16..1.30) | 1.31 (1.25..1.36) | +0.08 | 0.09 | 0.03 | 0.9 | within noise |
| rmsd_bb_dimer | P182L | 1.23 (1.16..1.30) | 1.17 (1.15..1.20) | -0.05 | 0.07 | 0.03 | 0.7 | within noise |
| rmsf_CA_all | H180Y | 0.58 (0.54..0.62) | 0.57 (0.53..0.63) | -0.01 | 0.03 | nan | 0.2 | within noise |
| rmsf_CA_all | P182L | 0.58 (0.54..0.62) | 0.56 (0.52..0.59) | -0.02 | 0.03 | nan | 0.6 | within noise |
| rmsf_CA_170_190 | H180Y | 0.86 (0.79..0.99) | 0.86 (0.77..0.92) | -0.01 | 0.06 | nan | 0.1 | within noise |
| rmsf_CA_170_190 | P182L | 0.86 (0.79..0.99) | 0.87 (0.81..0.95) | +0.01 | 0.06 | nan | 0.1 | within noise |
| rmsf_CA_335_345 | H180Y | 0.48 (0.38..0.56) | 0.45 (0.35..0.53) | -0.02 | 0.06 | nan | 0.4 | within noise |
| rmsf_CA_335_345 | P182L | 0.48 (0.38..0.56) | 0.47 (0.38..0.51) | -0.01 | 0.05 | nan | 0.2 | within noise |
| rmsf_CA_495_505 | H180Y | 0.50 (0.43..0.63) | 0.47 (0.41..0.52) | -0.03 | 0.05 | nan | 0.5 | within noise |
| rmsf_CA_495_505 | P182L | 0.50 (0.43..0.63) | 0.51 (0.44..0.56) | +0.01 | 0.05 | nan | 0.1 | within noise |
