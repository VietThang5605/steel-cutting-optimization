"""Stress test chiều "mô hình quá lỏng".

Giải MILP (HiGHS, thời gian ngắn) với nhiều hàm mục tiêu thăm dò khác nhau để ép solver khai thác chỗ hở của mô hình
(nếu có), rồi đưa từng nghiệm tìm được qua bộ kiểm tra khả thi ĐỘC LẬP (indep_check.py).  Mọi nghiệm khả thi của MILP
đều phải qua bộ kiểm tra; nếu có vi phạm thì hoặc MILP thiếu/yếu một ràng buộc, hoặc bộ kiểm tra hiểu sai luật.

usage: stress_probe.py NAME OUTDIR [--tl 45] [--probes p1,p2,..] [--seeds 3] [--dat DAT]"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm, indep_check as ic
from check_instances import BASE


def probe_cost(m, X, I, name, seed=0):
    n = len(m.key)
    if name == "orig":
        return list(m.cost)
    c = [0.0] * n
    rng = np.random.default_rng(seed)
    for j, k in enumerate(m.key):
        t = k[0]
        if name == "max_served" and t == "v":
            _, o, cc, jj = k; c[j] = -I.D[cc] * I.wo[o]
        elif name == "max_strips" and t == "alpha" and k[2] >= 2:
            c[j] = -1e3
        elif name == "max_leftover" and t == "y":
            c[j] = -1.0
        elif name == "max_passes" and t == "delta" and k[2] >= 2:
            c[j] = -1e3
        elif name == "max_coils" and t == "alpha" and k[2] == 1:
            c[j] = -1e4
        elif name == "max_partial" and t == "gP":
            c[j] = -1e4
        elif name == "max_over" and t == "up":
            c[j] = -1.0
        elif name == "max_under" and t == "um":
            c[j] = -1.0
        elif name == "max_slit" and t == "alpha" and k[2] == 2:
            c[j] = -1e3
        elif name == "max_piece_weight" and t == "u":
            c[j] = -1.0
        elif name == "max_xh" and t == "xh":
            c[j] = -1.0
        elif name == "max_set_weight" and t in ("u", "z"):
            c[j] = -1.0
        elif name == "max_x" and t == "x":
            c[j] = -1.0
        elif name == "min_x" and t == "x":
            c[j] = 1.0
        elif name == "max_scrap_retail" and t in ("zr", "zs"):
            c[j] = -1.0
        elif name.startswith("random") and m.integer[j]:
            c[j] = float(rng.uniform(-1, 1) * 1e3)
    return c


PROBES = ["orig", "max_served", "max_strips", "max_leftover", "max_passes", "max_coils", "max_partial", "max_over",
          "max_under", "max_slit", "max_piece_weight", "max_x", "min_x", "max_scrap_retail"]


def run_probe(I, m, X, name, seed, tl, orig_cost, out):
    pc = probe_cost(m, X, I, name, seed)
    m.cost = pc
    h = sm.to_highs(m)
    h.setOptionValue("time_limit", tl); h.setOptionValue("threads", 1); h.setOptionValue("mip_rel_gap", 1e-3)
    h.setOptionValue("output_flag", False); h.setOptionValue("random_seed", seed)
    t0 = time.time(); h.run(); el = time.time() - t0
    m.cost = orig_cost
    info = h.getInfo()
    res = dict(probe=name, seed=seed, status=h.modelStatusToString(h.getModelStatus()), wall_s=round(el, 1),
               has_solution=info.primal_solution_status == 2)
    if not res["has_solution"]:
        return res
    val = np.array(h.getSolution().col_value)[:len(m.key)]
    sol = ic.from_model(I, X, val)
    V, inf = ic.check(I, sol)
    z_model = float(np.dot(orig_cost, val))
    res.update(probe_obj=round(info.objective_function_value, 2), coils=len(sol), violations=len(V),
               rules=sorted({v[0] for v in V}), examples=[list(map(str, v)) for v in V[:5]],
               binding={r: [k, b] for r, (k, b, mn) in inf["slack"].items()},
               Z_model_orig=round(z_model, 2), Z_checker=round(inf["Z"], 2),
               Z_model_minus_checker=round(z_model - inf["Z"], 2))
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("out")
    ap.add_argument("--tl", type=float, default=45); ap.add_argument("--probes", default=",".join(PROBES))
    ap.add_argument("--seeds", type=int, default=0, help="số probe ngẫu nhiên thêm")
    ap.add_argument("--dat", default=None); ap.add_argument("--sym", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    I = sm.load_instance(a.dat or f"{BASE}/{a.name}/{a.name}.dat")
    m, X = sm.build_model(I, symmetry=a.sym)
    orig = list(m.cost)
    todo = [(p, 0) for p in a.probes.split(",")] + [("random", s) for s in range(1, a.seeds + 1)]
    allres = []
    for p, sd in todo:
        r = run_probe(I, m, X, p, sd, a.tl, orig, a.out)
        allres.append(r)
        print(json.dumps(r, ensure_ascii=False), flush=True)
        json.dump(allres, open(f"{a.out}/stress_{a.name}.json", "w"), ensure_ascii=False, indent=1)
