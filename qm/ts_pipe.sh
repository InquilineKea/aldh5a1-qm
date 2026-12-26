#!/usr/bin/env bash
# Fresh-process frozen-cap TS refinement and endpoint validation.
set -euo pipefail
g=${1%.opt.xyz}; t=$2; P=${QM_PYTHON:-env/bin/python}
require_converged() {
  "$P" - "$1" <<'PY'
import json, sys
m = json.load(open(sys.argv[1] + '.opt.json'))
if m.get('converged') is not True:
    raise SystemExit('Unconverged geometry retained; stopping TS pipeline: ' + sys.argv[1])
PY
}
[ -f "$g.hessian.npy" ] || "$P" qm/run_freq.py "$g" > "$g.freq.out" 2>&1
[ -f "$t.TS.opt.xyz" ] || "$P" qm/run_ts_cart.py "$g.opt.xyz" "$t.TS" --hess "$g.hessian.npy" > "$t.TS.out" 2>&1
require_converged "$t.TS"
[ -f "$t.TS.hessian.npy" ] || "$P" qm/run_freq.py "$t.TS" > "$t.TS.freq.out" 2>&1
"$P" - "$t.TS.opt.json" <<'PY'
import json, sys
m = json.load(open(sys.argv[1]))
f = m.get('freqs_cm1', [])
if not f or min(f) >= 0:
    raise SystemExit('No imaginary mode; not a TS. Outputs retained.')
print('Raw negative frequencies (including soft modes):', [x for x in f if x < 0])
PY
"$P" qm/displace.py "$t.TS.opt.xyz" "$t" > "$t.disp.out" 2>&1
for d in fwd rev; do
  [ -f "$t.$d.opt.xyz" ] || "$P" qm/run_opt.py "$t.${d}0.xyz" "$t.$d" > "$t.$d.out" 2>&1
  require_converged "$t.$d"
  [ -f "$t.$d.hessian.npy" ] || "$P" qm/run_freq.py "$t.$d" > "$t.$d.freq.out" 2>&1
done
# Connectivity and method/region comparisons still require scientific review.
