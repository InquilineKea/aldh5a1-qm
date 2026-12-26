#!/bin/bash
set -x
# 1. oxyanion-hole pose: restrain O1(48)-ND2(26) to 2.9 A
QM_FAST=1 ./go.sh run/OXYc.out env/bin/python qm/run_opt.py run/R_RC.opt.xyz run/OXYc --set 48 26 2.9 --maxsteps 25
# 2. release restraints
QM_FAST=1 ./go.sh run/OXY.out env/bin/python qm/run_opt.py run/OXYc.opt.xyz run/OXY --maxsteps 20
# 3. 1,2-addition scan from the released pose, small steps, xtb pre-relax per point
QM_FAST=1 ./go.sh run/OXY_add12.scan.out env/bin/python scanC.py run/OXY.opt.xyz run/OXY_add12 11 49 3.0,2.7,2.4,2.2,2.0,1.85 --maxsteps 10
# 4. free optimisation from the shortest S-C1 point: is the thiohemiacetal a minimum?
QM_FAST=1 ./go.sh run/OXY_THA.out env/bin/python qm/run_opt.py run/OXY_add12.scan05.opt.xyz run/OXY_THA --maxsteps 30
env/bin/python mon.py run/OXY | tail -1 > run/chainC.summary
for i in 0 1 2 3 4 5; do env/bin/python mon.py run/OXY_add12.scan0$i 2>/dev/null | tail -1 >> run/chainC.summary; done
env/bin/python mon.py run/OXY_THA 2>/dev/null | tail -3 >> run/chainC.summary
