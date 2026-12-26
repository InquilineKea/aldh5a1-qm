#!/bin/bash
# usage: ts.sh IN.xyz TAG labA labB vals ; full staged TS search, restartable; exit 3 = no interior scan maximum, 4 = TS not valid
cd ~/repos/aldh5a1; export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib; P=env/bin/python; t=$2
[ -e $t.guess.xyz ] || $P redox/tsstep.py scan "$@" || exit $?
[ -e $t.guess.hess.npy ] || $P redox/tsstep.py hess $t || exit 1
[ -e $t.TS.opt.xyz ] || $P redox/tsstep.py opt $t || exit 1
$P qm/run_freq.py $t.TS || exit 1
n=$($P -c "import json;m=json.load(open('$t.TS.opt.json'));print(m['n_imag'] if m['converged'] else -1)"); echo "TS $t nimag(or -1 if unconverged) $n"
[ "$n" = 1 ] || exit 4
$P redox/tsstep.py disp $t
for e in fwd rev; do $P qm/run_opt.py $t.$e.xyz $t.$e && $P qm/run_freq.py $t.$e || exit 1; done
