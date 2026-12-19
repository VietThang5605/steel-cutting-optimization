"""Kiểm tra mô hình: cố định các quyết định rời rạc theo nghiệm Zenodo, giải LP phần liên tục (HiGHS) và so Z với Bảng 6.
Các hàng big-M (c27, c38) được nới tối đa 0.3 đơn vị (có phạt) vì nghiệm Zenodo dùng dung sai nguyên IntFeasTol=1e-5 của Gurobi.
Dùng:  python check_fixed_solutions.py PS04 PS06 AS02 ...   (đặt SP_DATASETS=thư mục chứa các folder instance nếu cần)"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm, zen_sol as zs, kpi
from check_instances import T6, BASE
OUT = "results"; os.makedirs(OUT, exist_ok=True)
PEN = 1e3   # cost per unit of violation (> any objective coefficient)
TOL = 0.3   # max violation allowed on big-M rows

def run(name):
    I = sm.load_instance(f"{BASE}/{name}/{name}.dat")
    m, X = sm.build_model(I)
    Z = zs.load_zenodo(f"{BASE}/{name}", name)
    fix = zs.discrete_values(I, X, Z)
    h = sm.to_highs(m, relax_binaries_fixed=fix, elastic=True)
    nv = len(m.key)
    h.changeColsCost(nv, np.arange(nv, dtype=np.int32), np.array(m.cost, dtype=float))
    ns = 2 * len(m.rows)
    bigM = {"c27", "c38"}            # rows with big-M * binary: Gurobi IntFeasTol (1e-5) x M (1e4..2.4e4) = 0.1..0.24 kg
    ub = np.zeros(ns); cs = np.full(ns, PEN)
    for ri, (cls, lo, hi, d) in enumerate(m.rows):
        if cls in bigM:
            ub[2 * ri] = ub[2 * ri + 1] = TOL
    idx = np.arange(nv, nv + ns, dtype=np.int32)
    h.changeColsCost(ns, idx, cs)
    h.changeColsBounds(ns, idx, np.zeros(ns), ub)
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
    t = time.time(); h.run(); dt = time.time() - t
    sol = np.array(h.getSolution().col_value)
    slack = sol[nv:]
    k = kpi.kpi(I, X, sol[:nv], m.cost)
    st = m.stats(); pd_ = T6[name]
    r = dict(instance=name, status=h.modelStatusToString(h.getModelStatus()), lp_s=round(dt, 1),
             model=st, paper=dict(cons=pd_[1], vars=pd_[2], binary=pd_[3]),
             vars_minus_paper=st['vars'] - pd_[2], binary_minus_paper=st['binary'] - pd_[3], coils=len(I.C),
             paper_Z=T6[name][5], Z=k["obj"], diff=round(k["obj"] - T6[name][5], 2),
             max_viol=float(slack.max()), n_viol=int((slack > 1e-7).sum()), kpi=k)
    return r

if __name__ == "__main__":
    for n in sys.argv[1:]:
        r = run(n)
        print(json.dumps({k: v for k, v in r.items() if k != "kpi"}, default=float), flush=True)
        print("   KPI", json.dumps(r["kpi"], default=float), flush=True)
        json.dump(r, open(f"{OUT}/fixedlp2_{n}.json", "w"), default=float, indent=1)
