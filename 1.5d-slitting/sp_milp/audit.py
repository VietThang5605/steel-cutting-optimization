#!/usr/bin/env python3
"""Kiểm toán một nghiệm đã lưu (.sol.npy từ run_gurobi.py --save) lên TỪNG HÀNG ràng buộc của sp_model.

  python audit.py NAME SOL.npy [--sym] [--dat PATH] [--tol 1e-6] [--json OUT.json]

In ra, theo từng lớp ràng buộc (c5 ... c51, c43, c44, c68):
  số hàng | số hàng chạm biên (độ dư <= tol) | vi phạm lớn nhất | (37) được đếm riêng
cùng với vi phạm cận biến, vi phạm tính nguyên, mục tiêu tính lại từ vector nghiệm, và kiểm tra (38) ở dạng
"nguyên văn" (big-M = B_c, như công thức (38) trong bài) bên cạnh dạng big-M thu nhỏ đang dùng.
Chỉ cần numpy (không cần scipy/gurobipy).  Thứ tự cột của file .npy phải là thứ tự biến của sp_model.build_model."""
import argparse, collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm
from check_instances import BASE

INF = float("inf")


def evaluate(m, val):
    """trả về dict lớp -> thống kê; độ dư = khoảng cách tới biên gần nhất của hàng (>=0 nếu khả thi)"""
    st = collections.OrderedDict()
    for cls, lo, hi, d in m.rows:
        cols = np.fromiter(d.keys(), dtype=np.int64, count=len(d))
        co = np.fromiter(d.values(), dtype=float, count=len(d))
        lhs = float(np.dot(co, val[cols]))
        viol = max(lo - lhs if lo > -INF else 0.0, lhs - hi if hi < INF else 0.0, 0.0)
        slack = min(lhs - lo if lo > -INF else INF, hi - lhs if hi < INF else INF)
        scale = max(1.0, abs(lo) if lo > -INF else 0.0, abs(hi) if hi < INF else 0.0)
        s = st.setdefault(cls, dict(rows=0, binding=0, max_viol=0.0, max_rel_viol=0.0, min_slack=INF, n_viol=0))
        s["rows"] += 1
        s["min_slack"] = min(s["min_slack"], slack)
        s["max_viol"] = max(s["max_viol"], viol)
        s["max_rel_viol"] = max(s["max_rel_viol"], viol / scale)
        s["_slack_list"] = s.get("_slack_list", [])
        s["_slack_list"].append(slack)
    return st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("sol"); ap.add_argument("--sym", action="store_true")
    ap.add_argument("--dat", default=None); ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    dat = a.dat or f"{BASE}/{a.name}/{a.name}.dat"
    I = sm.load_instance(dat)
    val = np.load(a.sol).astype(float)
    out = dict(instance=a.name, sol=os.path.basename(a.sol), sym=a.sym, tol=a.tol)
    for label, bw in (("big-M của (38) = Bw (bản đang dùng)", True), ("(38) nguyên văn, big-M = B_c", False)):
        m, X = sm.build_model(I, symmetry=a.sym, bigm_weight=bw)
        assert len(m.key) == len(val), f"độ dài nghiệm {len(val)} != số biến {len(m.key)}: sai --sym hay sai instance?"
        print(f"\n===== {a.name}: {label} =====")
        print("mô hình:", m.stats())
        # cận biến và tính nguyên
        lb, ub = np.array(m.lb, float), np.array(m.ub, float)
        bviol = np.maximum(np.maximum(lb - val, val - ub), 0.0)
        ivar = np.array(m.integer, bool)
        iviol = np.abs(val[ivar] - np.round(val[ivar]))
        print(f"cận biến: vi phạm lớn nhất {bviol.max():.3g} | tính nguyên: lệch lớn nhất {iviol.max() if iviol.size else 0:.3g}")
        obj = float(np.dot(np.array(m.cost, float), val))
        print(f"mục tiêu tính lại từ vector nghiệm: {obj:.2f}")
        st = evaluate(m, val)
        print(f"{'lớp':6s} {'số hàng':>10s} {'chạm biên':>10s} {'%':>6s} {'vi phạm max':>12s} {'vi phạm tương đối':>18s}")
        tot_rows = tot_bind = 0
        res = {}
        for cls, s in st.items():
            sl = np.array(s.pop("_slack_list"))
            s["binding"] = int((sl <= a.tol).sum())
            s["n_viol"] = int((sl < -a.tol).sum())
            tot_rows += s["rows"]; tot_bind += s["binding"]
            print(f"{cls:6s} {s['rows']:10d} {s['binding']:10d} {100.0 * s['binding'] / s['rows']:6.1f} {s['max_viol']:12.3g} {s['max_rel_viol']:18.3g}")
            res[cls] = dict(s, min_slack=(None if s["min_slack"] == INF else s["min_slack"]))
        print(f"{'tổng':6s} {tot_rows:10d} {tot_bind:10d} {100.0 * tot_bind / max(tot_rows, 1):6.1f}")
        worst = max(((c, s["max_viol"]) for c, s in st.items()), key=lambda t: t[1])
        print(f"vi phạm lớn nhất trên mọi hàng: {worst[1]:.3g} (lớp {worst[0]})")
        out["bigM_Bw" if bw else "literal_38"] = dict(stats=m.stats(), objective=obj, max_bound_violation=float(bviol.max()),
                                                     max_integrality_gap=float(iviol.max()) if iviol.size else 0.0,
                                                     worst_class=worst[0], worst_violation=worst[1], classes=res)
        n37 = st.get("c37", dict(rows=0, binding=0))
        print(f"hàng (37) δ_i+ρ<=1: {n37['rows']} hàng, {n37['binding']} chạm biên tại nghiệm này")
    if a.json:
        json.dump(out, open(a.json, "w"), ensure_ascii=False, indent=1, default=float)
        print("\nđã ghi", a.json)


if __name__ == "__main__":
    main()
