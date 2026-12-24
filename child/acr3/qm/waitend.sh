#!/bin/bash
# waitend.sh FILE-OR-STRING... : block until FILE exists, or (with -g STR FILE) until FILE contains STR
cd "$(dirname "$0")/.."
if [ "$1" = -g ]; then while ! grep -q -- "$2" "$3" 2>/dev/null; do sleep 30; done; else while [ ! -e "$1" ]; do sleep 30; done; fi; date -u
