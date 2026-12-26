#!/bin/bash
# TS attempt from the 1.4 scan maximum: guess Hessian -> TS opt -> freqs -> IRC ends. Restartable.
export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib:$LD_LIBRARY_PATH
QM_FAST=1 ./go.sh run3/TS14.out env/bin/python ts2.py run3/HSCAN.scan06.opt.xyz run3/TS14 59 42 --maxsteps 50 --nofreqends
