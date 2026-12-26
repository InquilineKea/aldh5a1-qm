#!/bin/bash
while kill -0 20611 2>/dev/null; do sleep 15; done
exec /home/ubuntu/repos/aldh5a1-qm/qm/gpuq.sh
