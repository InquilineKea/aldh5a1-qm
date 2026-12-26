#!/bin/bash
QM_FAST=1 ./go.sh run2/CNADr.out env/bin/python qm/run_opt.py run2/CNAD_restart.xyz run2/CNADr --maxsteps 25
for x in b3lyp-d3bj wb97x-d3bj; do
  ./go.sh run2/sp_RC_$x.out env/bin/python sp2.py run2/RC.opt.xyz run2/sp_RC_$x $x def2-tzvp
  ./go.sh run2/sp_MICHen_$x.out env/bin/python sp2.py run2/MICHen.opt.xyz run2/sp_MICHen_$x $x def2-tzvp
  ./go.sh run2/sp_A195_$x.out env/bin/python sp2.py run2/SCAN12.scan00.opt.xyz run2/sp_A195_$x $x def2-tzvp
  ./go.sh run2/sp_KETO_$x.out env/bin/python sp2.py run2/KETO.opt.xyz run2/sp_KETO_$x $x def2-tzvp
  ./go.sh run2/sp_CNAD_$x.out env/bin/python sp2.py run2/CNADr.opt.xyz run2/sp_CNAD_$x $x def2-tzvp
done
