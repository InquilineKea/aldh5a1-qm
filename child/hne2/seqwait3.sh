#!/bin/bash
while pgrep -f "run_opt.py run2/MICHen" >/dev/null || pgrep -f "chainJ.sh" >/dev/null; do sleep 60; done
./chainK.sh
