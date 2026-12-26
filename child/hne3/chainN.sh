#!/bin/bash
QM_FAST=1 ./go.sh run3/HSCAN.out env/bin/python scan2.py run2/RC.opt.xyz run3/HSCAN 59 42 2.3,2.0,1.8,1.6,1.5,1.45,1.4,1.35,1.3 --maxsteps 25
QM_FAST=1 ./go.sh run3/PROD.out env/bin/python qm/run_opt.py run3/HSCAN.scan08.opt.xyz run3/PROD --maxsteps 35
for x in b3lyp-d3bj wb97x-d3bj; do
  ./go.sh run3/sp_HMAX_$x.out env/bin/python sp2.py run3/HSCAN.scan06.opt.xyz run3/sp_HMAX_$x $x def2-tzvp
  ./go.sh run3/sp_PROD_$x.out env/bin/python sp2.py run3/PROD.opt.xyz run3/sp_PROD_$x $x def2-tzvp
done
