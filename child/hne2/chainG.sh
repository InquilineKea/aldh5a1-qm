#!/bin/bash
# Michael (C3) adduct formation: restrained at 1.90, then free
QM_FAST=1 ./go.sh run2/MICH_c.out env/bin/python qm/run_opt.py run2/MICH.xyz run2/MICH_c --set 11 51 1.90 --maxsteps 25
QM_FAST=1 ./go.sh run2/MICHen.out env/bin/python qm/run_opt.py run2/MICH_c.opt.xyz run2/MICHen --maxsteps 35
