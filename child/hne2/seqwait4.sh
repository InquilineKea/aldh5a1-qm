#!/bin/bash
while pgrep -f "chainK.sh" >/dev/null; do sleep 60; done
./chainL.sh
