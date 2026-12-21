#!/bin/zsh
# A/B 300 giây, 3 seed, 7 instance còn lại, bộ sinh tree15 (cùng cách chạy với chay_AB_cuoi.sh, khoảng 3 giờ 45 phút).
export PYTHONDONTWRITEBYTECODE=1 KD_OUT=khoi_dau_tree15
cd "$(dirname "$0")"
for s in 1 2 3; do for n in PS02 PS04 PS12 PS06 PS08 AS02 AS04; do for t in 60 0; do
 ${PYTHON:-python3} khoi_dau.py $n $s 300 $t tree15 2>&1 | grep --line-buffered -E '^KQ|Error|Traceback'
done; done; done
