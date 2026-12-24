#!/bin/bash
# Michael adduct formation: restrained at 1.90 then free; then outward scan
QM_FAST=1 ./go.sh run2/MICH_c.out env/bin/python qm/run_opt.py run2/MICH.xyz run2/MICH_c --set 11 51 1.90 --maxsteps 25
QM_FAST=1 ./go.sh run2/MICHen.out env/bin/python qm/run_opt.py run2/MICH_c.opt.xyz run2/MICHen --maxsteps 35
QM_FAST=1 ./go.sh run2/SCANM.out env/bin/python scan2.py run2/MICH_c.opt.xyz run2/SCANM 11 51 1.9,2.1,2.3,2.5,2.7,2.9,3.2 --maxsteps 25
