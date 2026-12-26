"""Refine an interior scan maximum only if it and its neighbors converged.
Usage: python qm/refine_scan.py SCAN_PREFIX TS_PREFIX
All failed and partial scans remain on disk; no scan value is a TS barrier.
"""
import glob
import json
from pathlib import Path
import subprocess
import sys

scan, target = sys.argv[1:]
paths = sorted(glob.glob(scan + '.scan[0-9][0-9].opt.json'))
points = [(p, json.loads(Path(p).read_text())) for p in paths]
status = {'scan': scan, 'target': target, 'status': 'scan_only', 'points': paths}
if len(points) < 3:
    status['reason'] = 'Fewer than three completed scan points'
else:
    k = max(range(len(points)), key=lambda i: points[i][1]['energy'])
    status['maximum'] = points[k][0]
    if k in (0, len(points) - 1):
        status['reason'] = 'No interior maximum in sampled interval'
    elif not all(m.get('converged') is True for _, m in points[k-1:k+2]):
        status['reason'] = 'Maximum or neighbor is unconverged'
    else:
        status['status'] = 'refinement_attempted'
        result = subprocess.run(['bash', 'qm/ts_pipe.sh', points[k][0][:-5] + '.xyz', target])
        status['returncode'] = result.returncode
        status['reason'] = 'Review frequencies and endpoint chemistry before assigning TS status'
Path(target + '.pipeline.json').write_text(json.dumps(status, indent=2) + '\n')
print(json.dumps(status, indent=2))
