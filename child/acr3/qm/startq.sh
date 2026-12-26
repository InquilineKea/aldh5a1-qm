#!/bin/bash
cd "$(dirname "$0")/.."; nohup setsid qm/queue.sh > runs/queue.nohup 2>&1 &
