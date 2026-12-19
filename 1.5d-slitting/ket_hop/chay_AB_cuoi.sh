#!/bin/zsh
# A/B 300 giây, 3 seed, 5 instance, bộ sinh tree15 (khoảng 160 phút).
export PYTHONDONTWRITEBYTECODE=1 KD_OUT=khoi_dau_tree15
cd "$(dirname "$0")"
for s in 1 2 3; do for n in AS12 AS10 PS10 AS06 AS08; do for t in 60 0; do
 ${PYTHON:-python3} khoi_dau.py $n $s 300 $t tree15 2>&1 | grep --line-buffered -E '^KQ|Error|Traceback'
done; done; done
