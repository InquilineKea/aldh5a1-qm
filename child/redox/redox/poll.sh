#!/bin/bash
cd ~/repos/aldh5a1; sleep ${1:-500}; tail -3 redox/queue.log; ls redox/done | tr '\n' ' '; echo; f=$(ls -t redox/log/*.log | head -1); grep -h " conv \|Error\|nimag\|^SCAN\|^TS\|^END\|FAILED" $f | tail -5 | cut -c1-260; grep -c "^Step" $f
