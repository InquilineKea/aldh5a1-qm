#!/bin/bash
# after MICHen free opt:
# 1. connected reactant: free relaxation outward from SCAN12 3.3 point
env/bin/python lastframe.py run2/SCAN12.scan06_optim.xyz run2/RCstart.xyz 2>/dev/null || cp run2/SCAN12.scan05.opt.xyz run2/RCstart.xyz
QM_FAST=1 ./go.sh run2/RC.out env/bin/python qm/run_opt.py run2/RCstart.xyz run2/RC --maxsteps 35
# 2. keto form of the Michael adduct
env/bin/python mk_keto.py run2/MICHen.opt.xyz run2/KETOstart.xyz
QM_FAST=1 ./go.sh run2/KETO.out env/bin/python qm/run_opt.py run2/KETOstart.xyz run2/KETO --maxsteps 35
# 3. Cys340-S-NAD C4N adduct: restrain to 1.9 then free
QM_FAST=1 ./go.sh run2/CNAD_c.out env/bin/python qm/run_opt.py run2/RC.opt.xyz run2/CNAD_c --set 11 42 1.9 --maxsteps 20
QM_FAST=1 ./go.sh run2/CNAD.out env/bin/python qm/run_opt.py run2/CNAD_c.opt.xyz run2/CNAD --maxsteps 30
