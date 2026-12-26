#!/bin/bash
export LD_LIBRARY_PATH=$PWD/env/lib/python3.10/site-packages/cutensor/lib:$LD_LIBRARY_PATH
QM_FAST=1 ./go.sh run3/TSx.out env/bin/python tsopt3.py
