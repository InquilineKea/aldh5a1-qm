#!/bin/bash
# ts_chain.sh TAG HESS_GUESS.npy : TS search from TAG.relax.opt.xyz, fresh-process frequencies, +/- displacement along
# the lowest mode (0.2 A max atom displacement) and free relaxations. Skips finished steps (resumable).
T=$1; H=$2; P=env/bin/python
[ -e $T.TS.opt.xyz ] || $P qm/run_ts_cart.py $T.relax.opt.xyz $T.TS --hess $H --maxsteps 60 >> $T.TS.out 2>&1
[ -e $T.TS.hessian.npy ] || $P qm/run_freq.py $T.TS.opt.xyz >> $T.TS.freq.out 2>&1
for s in p:0.2 m:-0.2; do k=${s%:*}
  [ -e $T.TS$k.start.xyz ] || $P qm/displace_mode.py $T.TS.opt.xyz $T.TS.hessian.npy 0 ${s#*:} $T.TS$k.start.xyz >> $T.TS.out 2>&1
  [ -e $T.TS$k.opt.xyz ] || $P qm/run_opt.py $T.TS$k.start.xyz $T.TS$k --maxsteps 150 >> $T.TS$k.out 2>&1
done
