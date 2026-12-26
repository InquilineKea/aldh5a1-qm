#!/bin/bash
QM_FAST=1 ./go.sh run2/MW.out env/bin/python scan2.py run2/Mstart.xyz run2/MW 11 51 3.3,3.0,2.7,2.4,2.15,1.9 --maxsteps 18
QM_FAST=1 ./go.sh run2/MICHen.out env/bin/python qm/run_opt.py run2/MW.scan05.opt.xyz run2/MICHen --maxsteps 35
