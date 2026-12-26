#!/bin/bash
# fresh-process frequencies with cuTENSOR on the library path (PCM Hessian memory fix)
cd ~/repos/aldh5a1; export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib
exec env/bin/python qm/run_freq.py "$@"
