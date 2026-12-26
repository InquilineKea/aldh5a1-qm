#!/bin/bash
QM_FAST=1 ./go.sh run/R_mich.scan.out env/bin/python scan2.py run/R_RC.opt.xyz run/R_mich 11 51 4.5,4.0,3.5,3.0,2.7,2.4,2.2,2.05,1.9 --maxsteps 7
./go.sh run/R_MichEnolate.out env/bin/python qm/run_opt.py run/R_mich.scan08.opt.xyz run/R_MichEnolate --maxsteps 30
QM_FAST=1 ./go.sh run/R_oxy_c1.out env/bin/python qm/run_opt.py run/R_add12.scan06.opt.xyz run/R_oxy_c1 --set 11 49 1.95 --set 48 26 2.9 --maxsteps 22
