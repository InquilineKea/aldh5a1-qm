#!/bin/bash
# DFT formation of the 1,2-adduct: restrained at 1.95, then free
QM_FAST=1 ./go.sh run2/ADD12_c.out env/bin/python qm/run_opt.py run2/ADD12_xtb30.xyz run2/ADD12_c --set 11 49 1.95 --maxsteps 25
QM_FAST=1 ./go.sh run2/ADD12.out env/bin/python qm/run_opt.py run2/ADD12_c.opt.xyz run2/ADD12 --maxsteps 35
