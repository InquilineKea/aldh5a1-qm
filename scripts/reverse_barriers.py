"""Re-reference the connected acrolein Michael saddle to its enolate endpoint."""
import json
from pathlib import Path
p = Path('child/acr3/runs')
ts = json.loads((p/'ACR_14.TS.opt.json').read_text())
en = json.loads((p/'ACR_14.rev.opt.json').read_text())
for k in ('charge', 'frozen', 'labels'):
    assert ts[k] == en[k], 'Mismatched ' + k
assert ts['converged'] and en['converged']
assert sum(f < 0 for f in ts['freqs_cm1']) == 1
assert all(f > 0 for f in en['freqs_cm1'])
rows = {'b3lyp-d3bj/def2-svp': (ts['energy']-en['energy'])*627.5095}
a = json.loads((p/'ACR_14.TS.opt.sp.json').read_text())
b = json.loads((p/'ACR_14.rev.opt.sp.json').read_text())
for method, v in a.items():
    assert v['converged'] and b[method]['converged']
    rows[method] = (v['energy']-b[method]['energy'])*627.5095
print(json.dumps({'reference': 'connected acrolein Michael enolate',
                  'units': 'kcal/mol, electronic energy', 'reverse_barriers': rows,
                  'not_established': 'escape from C2-protonated adduct or enzyme inhibition irreversibility'}, indent=2))
