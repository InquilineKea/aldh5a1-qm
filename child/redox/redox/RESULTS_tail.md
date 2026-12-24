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
