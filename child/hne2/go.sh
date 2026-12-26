#!/bin/bash
# launcher: sets cutensor path; usage: go.sh OUT cmd...
export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib
out=$1; shift; "$@" > $out 2>&1
