#!/bin/bash
while pgrep -f "scan2.py run2/SCAN12" >/dev/null; do sleep 60; done
./chainI.sh
