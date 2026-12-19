#!/bin/zsh
# A/B 3.600 giây trên AS10, AS12, seed 1, bộ sinh tree15 (khoảng 4 giờ). Lượt nào đã có .json thì bỏ qua.
export PYTHONDONTWRITEBYTECODE=1 KD_OUT=khoi_dau_tree15
cd "$(dirname "$0")"
for t in 60 0; do for n in AS12 AS10; do
 [ $t = 60 ] && tag=${n}_B_tree15_T3600_s1 || tag=${n}_A_T3600_s1
 [ -s ket_qua/$KD_OUT/$tag.json ] && { echo "BO QUA $tag (da xong)"; continue; }
 echo "BAT DAU $tag $(date +%H:%M)"
 ${PYTHON:-python3} khoi_dau.py $n 1 3600 $t tree15 2>&1 | grep --line-buffered -E '^KQ|Error|Traceback'
done; done
