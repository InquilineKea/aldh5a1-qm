#!/bin/bash
# wait for current chain to finish, then run chainG
while pgrep -f "chainF.sh" >/dev/null; do sleep 60; done
./chainG.sh
