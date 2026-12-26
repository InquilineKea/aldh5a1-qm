#!/bin/bash
# block until "end TAG" appears in queue.log or any new FAILED marker
cd ~/repos/aldh5a1; f=$(ls redox/done | grep -c FAILED)
while ! grep -q "^end $1 " redox/queue.log && [ $(ls redox/done | grep -c FAILED) -eq $f ] && pgrep -f queue.sh >/dev/null; do sleep 15; done
date -u +%T; tail -4 redox/queue.log; ls redox/done | grep FAILED | tr '\n' ' '
