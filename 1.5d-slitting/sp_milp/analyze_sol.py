"""Kiểm tra kỹ một nghiệm Gurobi (.sol.npy): tách Z của mô hình theo thành phần, so với bộ kiểm tra độc lập,
cố định biến rời rạc rồi giải lại phần liên tục (HiGHS), liệt kê luật chạm biên, so với nghiệm Zenodo.
usage: analyze_sol.py NAME SOL.npy [--lp]"""
import sys, os, json, time
PK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PK)
import numpy as np
import sp_model as sm, zen_sol as zs, indep_check as IC
BASE = os.environ.get("SP_DATASETS", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "datasets"))
name, solf = sys.argv[1], sys.argv[2]
do_lp = "--lp" in sys.argv
t0 = time.time()
I = sm.load_instance(f"{BASE}/{name}/{name}.dat")
m, X = sm.build_model(I, symmetry=True)
vals = np.load(solf)
assert len(vals) == len(m.key), (len(vals), len(m.key))
print(f"[{time.time()-t0:.0f}s] model {m.stats()}")
cost = np.array(m.cost)
Zm = float(cost @ vals)
print("Z_model = cost·x =", round(Zm, 2))
# ---- thành phần của Z theo mô hình (theo loại biến)
comp = {}
for j, k in enumerate(m.key):
    if cost[j] != 0.0:
        comp[k[0]] = comp.get(k[0], 0.0) + cost[j] * vals[j]
print("thành phần Z_model theo loại biến:", {k: round(v, 2) for k, v in comp.items()})
sol = IC.from_model(I, X, vals)
V, inf = IC.check(I, sol)
print("checker: vi phạm", len(V), "| Z =", round(inf["Z"], 2), "| f1 =", round(inf["f1"], 2), "f2 =", round(inf["f2"], 2), "f3 =", round(inf["f3"], 2),
      "| retail", inf["retail"], "scrap", inf["scrap"])
# f1,f2,f3 theo mô hình
f1m = (comp.get("zr", 0) + comp.get("zs", 0) + comp.get("alpha", 0) + comp.get("x", 0)) / sm.OM1
f2m = comp.get("t", 0) + comp.get("Cmax", 0)
f3m = (comp.get("up", 0) + comp.get("um", 0)) / sm.OM3
print("model: 10*f1 =", round(sm.OM1 * f1m, 2), "(f1 =", round(f1m, 2), ") f2 =", round(f2m, 2), "f3 =", round(f3m, 2))
print("lệch Z_model - Z_checker =", round(Zm - inf["Z"], 2), "| theo thành phần: 10*f1:", round(sm.OM1 * (f1m - inf["f1"]), 2),
      "f2:", round(f2m - inf["f2"], 2), "30*f3:", round(sm.OM3 * (f3m - inf["f3"]), 2))
# ---- phân loại dải thừa: mô hình chọn retail/phế (theta) so với điều kiện hợp lệ do bộ kiểm tra tính
mis = []
for c, s in sol.items():
    y = s["leftover"]
    if y <= 0.05: continue
    D, W, x, i = I.D[c], I.W[c], s["x"], int(s["passes"])
    z = D * y * x / i
    retail_ok = (y >= I.a - 0.05 and z >= I.bmin - 0.2 and y <= W - 2 * I.r - I.wlow[c] + 0.05)
    th = vals[X["theta", c]] > 0.5
    if retail_ok != th:
        mis.append((c, "mô hình=retail" if th else "mô hình=phế", "bộ kiểm tra=retail" if retail_ok else "bộ kiểm tra=phế", round(D * y * x, 1)))
print("cuộn có dải thừa mà mô hình phân loại khác bộ kiểm tra:", len(mis), "| tổng khối lượng dải thừa của chúng:", round(sum(r[3] for r in mis), 1))
for r in mis[:8]: print("   ", r)
# ---- luật chạm biên
print("luật (số lần kiểm, số lần chạm biên, độ dư nhỏ nhất):")
for r, (n, b, mn) in sorted(inf["slack"].items()):
    print(f"   {r}: {n}, {b}, {mn:.4g}")
# ---- so với nghiệm Zenodo
try:
    Zn = zs.load_zenodo(f"{BASE}/{name}", name)
    solz = IC.from_zenodo(I, Zn)
    Vz, infz = IC.check(I, solz)
    if solz:
        print(f"Zenodo: {len(solz)} cuộn, Z_checker = {infz['Z']:.2f}; mô hình: {len(sol)} cuộn")
        only_new = sorted(set(sol) - set(solz)); only_old = sorted(set(solz) - set(sol))
        both = sorted(set(sol) & set(solz))
        diff = [c for c in both if (sol[c]["line"], sol[c]["speed"], sol[c]["passes"], round(sol[c]["x"], 1), tuple(sorted(sol[c]["strips"]))) !=
                (solz[c]["line"], solz[c]["speed"], solz[c]["passes"], round(solz[c]["x"], 1), tuple(sorted(solz[c]["strips"])))]
        print("  cuộn chỉ có ở nghiệm mới:", len(only_new), "| chỉ có ở nghiệm Zenodo:", len(only_old), "| có ở cả hai nhưng khác:", len(diff), "/", len(both))
        print("  Z theo thành phần  mới / Zenodo: f1", round(inf["f1"], 1), "/", round(infz["f1"], 1), " f2", round(inf["f2"], 1), "/", round(infz["f2"], 1),
              " f3", round(inf["f3"], 1), "/", round(infz["f3"], 1))
        print("  luật chạm biên chỉ xuất hiện ở nghiệm mới (chạm biên ở mới, 0 lần ở Zenodo):")
        for r, (n, b, mn) in sorted(inf["slack"].items()):
            bz = infz["slack"].get(r, (0, 0, 0))[1]
            if b > 0 and bz == 0: print(f"     {r}: mới {b}/{n}, Zenodo {bz}")
except Exception as e:
    print("Zenodo so sánh bỏ qua:", repr(e)[:120])
# ---- cố định biến rời rạc, giải lại phần liên tục
if do_lp:
    fix = {j: float(round(vals[j])) for j in range(len(m.key)) if m.integer[j]}
    h = sm.to_highs(m, relax_binaries_fixed=fix)
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 2); h.run()
    st = h.modelStatusToString(h.getModelStatus())
    zlp = h.getInfo().objective_function_value if st == "Optimal" else None
    print(f"[{time.time()-t0:.0f}s] LP với biến rời rạc cố định: {st}, Z_LP =", None if zlp is None else round(zlp, 2),
          "| Z_model - Z_LP =", None if zlp is None else round(Zm - zlp, 2), "| Z_LP - Z_checker =", None if zlp is None else round(zlp - inf["Z"], 2))
    if zlp is not None:
        x = np.array(h.getSolution().col_value)
        sol2 = IC.from_model(I, X, x); V2, inf2 = IC.check(I, sol2)
        print("  nghiệm sau khi giải lại: vi phạm", len(V2), "Z_checker =", round(inf2["Z"], 2))
