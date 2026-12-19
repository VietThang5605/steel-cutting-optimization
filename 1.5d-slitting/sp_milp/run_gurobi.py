#!/usr/bin/env python3
"""Solve one instance of the Sierra-Paradinas et al. (2024) MILP with Gurobi.
  python run_gurobi.py PS02.dat --zen ./PS02 --name PS02 --threads 8 --tl 3600 [--sym]
--zen DIR  : folder with the Zenodo solution files; also checks that the model accepts that solution (fixes
             the discrete decisions, solves the LP) and prints its objective.
Requires: gurobipy (with a licence big enough for the instance), numpy, scipy is NOT needed here."""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm
import kpi as K
import indep_check as IC

PAPER = {  # Table 6 of the paper: (Z, time s, Gurobi 10.0, 8 CPUs, 32 GB)
    "AS02": (1866610, 1331), "PS02": (1218442, 39), "PS04": (981550, 21)}

ap = argparse.ArgumentParser()
ap.add_argument("dat"); ap.add_argument("--name", default=None)
ap.add_argument("--zen", default=None); ap.add_argument("--sym", action="store_true")
ap.add_argument("--tl", type=float, default=3600); ap.add_argument("--threads", type=int, default=0)
ap.add_argument("--gap", type=float, default=1e-4); ap.add_argument("--out", default=".")
ap.add_argument("--mipstart", action="store_true", help="dùng nghiệm Zenodo (cần --zen) làm nghiệm khởi đầu")
ap.add_argument("--seed", type=int, default=None, help="tham số Seed của Gurobi (đo độ biến thiên)")
ap.add_argument("--tag", default="", help="hậu tố tên file kết quả")
ap.add_argument("--save", action="store_true", help="lưu vector nghiệm cuối (.sol.npy, thứ tự cột của mô hình) để kiểm tra lại")
a = ap.parse_args()
name = a.name or os.path.splitext(os.path.basename(a.dat))[0]
I = sm.load_instance(a.dat)
m, X = sm.build_model(I, symmetry=a.sym)
print(name, m.stats(), flush=True)
import gurobipy as gp
if a.zen:
    import zen_sol as zs
    Z = zs.load_zenodo(a.zen, name)
    fix = zs.discrete_values(I, X, Z)
    g0, xs0, nsl = sm.fixed_lp_gurobi(m, fix, threads=a.threads)
    print("Zenodo discrete decisions fixed -> status", g0.Status, "objective", round(g0.ObjVal, 2),
          "(paper Z = %s)" % PAPER.get(name, ("?",))[0], flush=True)
    print("  (nới tối đa 0.3 trên các hàng big-M c27/c38 có phạt; độ nới đã dùng:",
          round(sum(v.X for v in g0.getVars()[len(m.key):]), 4), ")", flush=True)
    print("  KPIs:", K.kpi(I, X, np.array([x.X for x in xs0]), m.cost), flush=True)
g, xs = sm.to_gurobi(m, threads=a.threads, time_limit=a.tl, gap=a.gap,
                     log=os.path.join(a.out, f"{name}{'_sym' if a.sym else ''}{a.tag}.gurobi.log"))
if a.seed is not None:
    g.Params.Seed = a.seed
if a.mipstart:
    assert a.zen, "--mipstart cần --zen"
    for x, x0 in zip(xs, xs0):
        x.Start = x0.X
    print("MIP start: nghiệm Zenodo, Z =", round(g0.ObjVal, 2), flush=True)
t0 = time.time(); g.optimize(); el = time.time() - t0
res = dict(instance=name, symmetry=a.sym, threads=a.threads, gurobi=".".join(map(str, gp.gurobi.version())),
           seed=a.seed, mipstart=a.mipstart, tag=a.tag, status=g.Status, wall_s=round(el, 1), runtime_s=round(g.Runtime, 1), obj=None, bound=g.ObjBound,
           gap=None, paper=PAPER.get(name))
if g.SolCount:
    res["obj"] = g.ObjVal; res["gap"] = g.MIPGap
    vals = np.array([x.X for x in xs])
    if a.save:
        np.save(os.path.join(a.out, f"{name}{'_sym' if a.sym else ''}{a.tag}.sol.npy"), vals)
    res["kpi"] = K.kpi(I, X, vals, m.cost)
    # kiểm tra khả thi độc lập (không dùng ràng buộc của MILP): nghiệm của Gurobi phải qua được
    V, inf = IC.check(I, IC.from_model(I, X, vals))
    res["indep_check"] = dict(violations=len(V), rules=sorted({v[0] for v in V}), examples=[list(map(str, v)) for v in V[:8]],
                              Z_checker=round(inf["Z"], 2), Z_model=round(float(g.ObjVal), 2))
    print("Kiểm tra độc lập:", res["indep_check"], flush=True)
print(json.dumps(res, indent=1, default=float))
# quỹ đạo cận dưới / nghiệm theo thời gian không cần: đã có trong file log
json.dump(res, open(os.path.join(a.out, f"{name}{'_sym' if a.sym else ''}{a.tag}.gurobi.json"), "w"), indent=1, default=float)
