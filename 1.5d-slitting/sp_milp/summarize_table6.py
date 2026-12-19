#!/usr/bin/env python3
"""Tóm tắt các lần chạy Bảng 6:  python summarize_table6.py results_table6
Với mỗi instance: Z tốt nhất / trung bình / xấu nhất giữa các seed, gap Gurobi, so với Z và gap của bài.
Quy ước Z của Gurobi là mục tiêu tìm được; gap = (Z - cận dưới) / Z do Gurobi báo."""
import collections, glob, json, os, sys
# Bảng 6 của bài: (Z, gap %, ghi chú)  ("a" = chưa chứng minh tối ưu trong 3600 s)
T6 = {"PS06": (1502368, 10.8), "PS08": (1860073, 2.9), "PS10": (1857757, 28.8),
      "AS04": (685284, 19.3), "AS06": (1192436, 39.6), "AS08": (1346256, 5.3)}
d = sys.argv[1] if len(sys.argv) > 1 else "results_table6"
runs = collections.defaultdict(list)
for f in sorted(glob.glob(os.path.join(d, "*.gurobi.json"))):
    r = json.load(open(f))
    runs[r["instance"]].append(r)
print(f"{'inst':5s} {'seed':>4s} {'Z (mình)':>12s} {'cận dưới':>12s} {'gap %':>7s} {'Z bài':>10s} {'gap bài %':>9s} {'Z/Zbài':>7s} {'s':>6s}  kiểm tra độc lập")
for n in T6:
    rs = runs.get(n, [])
    for r in rs:
        z = r.get("obj"); gap = r.get("gap"); lb = r.get("bound")
        ic = r.get("indep_check") or {}
        zb, gb = T6[n]
        print(f"{n:5s} {str(r.get('seed')):>4s} {('%.0f' % z) if z is not None else '-':>12s} {('%.0f' % lb) if lb is not None else '-':>12s} "
              f"{('%.1f' % (100 * gap)) if gap is not None else '-':>7s} {zb:10d} {gb:9.1f} {('%.4f' % (z / zb)) if z else '-':>7s} {r.get('wall_s', 0):6.0f}"
              f"  vi phạm={ic.get('violations', '?')}")
    zs = [r["obj"] for r in rs if r.get("obj") is not None]
    if len(zs) > 1:
        print(f"{'':5s} {'':>4s} Z: min {min(zs):.0f} / TB {sum(zs)/len(zs):.0f} / max {max(zs):.0f}  (độ rộng {100*(max(zs)-min(zs))/min(zs):.2f}% giữa các seed)")
