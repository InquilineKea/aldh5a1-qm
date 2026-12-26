#!/bin/bash
# assemble RESULTS.md = hand-written sections + tables from collect.py + failure list; then tarball
cd ~/repos/aldh5a1
env/bin/python redox/collect.py > redox/tables.md
{ cat redox/RESULTS_head.md; [ -e redox/RESULTS_ts2.md ] && cat redox/RESULTS_ts2.md
  echo; echo "## 7. Stationary points: energies (Eh), frequencies"; echo
  echo "E, ZPE and Gvib at B3LYP-D3BJ/def2-SVP/C-PCM eps 4. TS_SOH340w2.TS is the rejected, unconverged point of the first attempt (kept for the record, not a stationary point). Scan points and staging geometries are constrained structures without frequencies and are not listed (files \`*.scan*\`, \`O_SS.pull*\`)."; echo
  sed -n '1,/^$/p' redox/tables.md
  echo "Single-point energies (Eh) on the same geometries, C-PCM eps 4 unless marked e78 (eps 78.4):"; echo
  sed -n '/^| tag | B3LYP\/TZVPD/,/^$/p' redox/tables.md
  echo "## 8. Reaction energies (kcal/mol, products minus reactants, electronic unless marked)"; echo
  sed -n '/^| reaction/,$p' redox/tables.md
  echo; echo "## 9. Failed, unconverged and deviating jobs (complete list, from FAILURES.txt)"; echo
  sed 's/^/- /' redox/FAILURES.txt
  echo; cat redox/RESULTS_tail.md; } > redox/RESULTS.md
tar czf aldh5a1_redox_results.tgz --exclude='*.tmp' --exclude='.lock' redox qm/redox qm/*.py scripts/09_redox_loop.py README_env.md
ls -la aldh5a1_redox_results.tgz; wc -l redox/RESULTS.md
