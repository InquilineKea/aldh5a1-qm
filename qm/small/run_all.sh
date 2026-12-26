#!/bin/bash
# CPU stream: intrinsic 1,2- vs 1,4-addition of CH3S- (B3LYP-D3BJ/def2-SVP/CPCM eps=4)
export QM_CPU=1 OMP_NUM_THREADS=6
cd /home/ubuntu/repos/aldh5a1-qm
for j in ACR_14 HNE_14 ACR_12 HNE_12 SSAH_12 CRO_14 HEX_14 HHE_14 CRO_12 HEX_12 HHE_12; do
  [ -f qm/small/$j.done ] && continue
  read S T < <(env/bin/python -c "import json;m=json.load(open('qm/small/$j.json'));print(m['S'],m['target'])")
  env/bin/python qm/run_scan_ts.py qm/small/$j.xyz qm/small/$j $S $T 2.9,2.7,2.5,2.4,2.3,2.2,2.1,2.0,1.9,1.85 > qm/small/$j.out 2>&1; touch qm/small/$j.done
done
