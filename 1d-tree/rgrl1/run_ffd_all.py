"""FFD thuan (khong LP) voi lap pattern toi da, tren 1000 instance; so sanh voi RGRL1 trong Bang 2/3/5 cua bai 1.
Cach dung:  python3 run_ffd_all.py [out_dir]   (can instances_all.json canh file nay, numba, pandas)"""
import os, sys, json, math, time
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ffd, rgrl1
out_dir = sys.argv[1] if len(sys.argv) > 1 else HERE
INST = json.load(open(os.environ.get("RGRL1_INST", os.path.join(HERE, "instances_all.json"))))
rows = []
for g in range(1, 11):
    for k in range(1, 101):
        I = INST[f"{g}_{k}"]
        l, d = rgrl1.merge_items(I["l"], I["d"])
        t1 = time.time()
        b, lo, le, npat, ok = ffd.ffd_metrics(I["L"], l, d)
        lb = math.ceil(int(l @ d) / I["L"])
        bal = b * I["L"] - int(l @ d) - (lo + le)          # phai = 0: bao toan vat lieu
        rows.append(dict(g=g, k=k, bars=b, loss=lo, leftover=le, lb=lb, npat=npat, bal=bal, S=int(l.min()), n=len(l), time=time.time() - t1))
F = pd.DataFrame(rows); F["gapbar"] = F.bars - F.lb
F.to_csv(os.path.join(out_dir, "ffd_all.csv"), index=False)
paper = pd.DataFrame({  # Bang 2, 3, 5 (cot RGR_L1) cua Bressan et al., Materials 2023, 16, 7133
 "g": range(1, 11),
 "bar_paper": [21.88,107.72,60.7,276.11,141.68,649.22,300.02,1393.22,1195.36,5631.52],
 "gap_paper": [1.12,1.58,1.14,1.80,1.19,1.92,1.18,2.22,1.69,4.42],
 "loss_paper": [135.81,646.43,196.73,864.38,232.15,1010.63,294.67,1260.82,814.75,3286.27],
 "left_paper": [599.61,693.39,525.83,637.62,625.08,699.69,570.61,676.49,628.24,1022.91]})
M = F.groupby("g").agg(bar_ffd=("bars", "mean"), gap_ffd=("gapbar", "mean"), loss_ffd=("loss", "mean"), left_ffd=("leftover", "mean")).reset_index().merge(paper, on="g")
M["dbar"] = M.bar_paper - M.bar_ffd; M["dgap"] = M.gap_paper - M.gap_ffd
M.round(3).to_csv(os.path.join(out_dir, "compare_paper_vs_ffd.csv"), index=False)
print("sai so bao toan vat lieu:", int((F.bal != 0).sum()), "/ 1000")
print(M.round(2).to_string(index=False))
