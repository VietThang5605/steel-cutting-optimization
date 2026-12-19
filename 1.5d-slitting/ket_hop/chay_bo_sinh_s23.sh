#!/bin/zsh
# Seed 2 và 3 cho tree15, rand, all (khoảng 60 phút).
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
for s in 2 3; do for g in tree15 rand all; do
 ${PYTHON:-python3} so_bo_sinh.py chay $g $s 60 PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12 2>&1 | grep -E '^KQ|Error|Traceback'
done; done
