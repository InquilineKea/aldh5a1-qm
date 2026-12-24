#!/bin/bash
QM_FAST=1 ./go.sh run/OXYs.scan.out env/bin/python scan2.py run/OXY.opt.xyz run/OXYs 11 49 3.6,3.3,3.0,2.8,2.6,2.4,2.2,2.05,1.9 --maxsteps 8
QM_FAST=1 ./go.sh run/OXY_THA.out env/bin/python qm/run_opt.py run/OXYs.scan08.opt.xyz run/OXY_THA --maxsteps 30
