#!/bin/bash
# final single points on optimised geometries: 4 functionals/def2-TZVPD at eps 4; B3LYP-D3BJ SVP and TZVPD at eps 78.4
cd ~/repos/aldh5a1; g=""; for t in "$@"; do g="$g redox/$t.opt.xyz"; done
env/bin/python qm/run_sp.py redox/sp.json $g --methods b3lyp-d3bj/def2-tzvpd,pbe0-d3bj/def2-tzvpd,wb97x-d3bj/def2-tzvpd,m062x-d3zero/def2-tzvpd
env/bin/python qm/run_sp.py redox/sp.json $g --methods b3lyp-d3bj/def2-svp,b3lyp-d3bj/def2-tzvpd --eps 78.4
