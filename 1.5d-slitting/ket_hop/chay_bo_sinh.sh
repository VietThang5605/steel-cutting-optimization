#!/bin/zsh
# So 5 bộ sinh mẫu trên 12 instance, seed 1, tối đa 60 giây chọn mẫu, 8 luồng (khoảng 50 phút).
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
for g in tree15 rand all tree ffd_k; do
 ${PYTHON:-python3} so_bo_sinh.py chay $g 1 60 PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12 2>&1 | grep -E '^KQ|Error|Traceback'
done
