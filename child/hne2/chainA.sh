#!/bin/bash
QM_FAST=1 ./go.sh run/R_add12.scan.out env/bin/python scan2.py run/R_add12.scan00.opt.xyz run/R_add12 11 49 2.8,2.5,2.3,2.15,2.0,1.9 --maxsteps 8 --start 1
./go.sh run/R_THA.out env/bin/python qm/run_opt.py run/R_add12.scan06.opt.xyz run/R_THA --maxsteps 45
