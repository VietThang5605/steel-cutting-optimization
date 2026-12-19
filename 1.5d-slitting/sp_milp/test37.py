#!/usr/bin/env python3
"""Kiểm thử RIÊNG ràng buộc (37)  δ_ci + ρ_cms ≤ 1  với i > p̂_cm  (số pass tối đa của cuộn c trên line m).

Vì sao cần: PS02, PS04, PS06, PS10, AS02, AS04 không có hàng (37) nào, nên stress test và đột biến chạy trên đó chưa hề thử
(37); trên PS08 (330 hàng) nghiệm Zenodo hầu như không dùng cuộn có hàng (37), nên đột biến ngẫu nhiên cũng ít chạm tới.
Cách làm: với từng cuộn có hàng (37) dựng instance MỘT cuộn (sp_model.subset_instance, mọi đơn tương thích đều tùy chọn),
lấy một nghiệm khả thi cho cuộn đó (HiGHS), rồi đột biến (line, tốc độ, số pass) đủ kiểu và so MILP (cố định các biến rời rạc,
giải LP phần còn lại) với bộ kiểm tra độc lập indep_check.  Hai bên phải luôn đồng ý.  Đặc biệt đếm các đột biến CHỈ vi phạm
p̂ (không vi phạm luật nào khác): MILP phải vô nghiệm đúng trong các trường hợp đó, và phải khả thi khi số pass = p̂.

usage: test37.py NAME [--coils 40] [--seed 1] [--out .]"""
import argparse, collections, copy, json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm, indep_check as ic
import diff_test as dt
from check_instances import BASE


def one_coil_solution(Ic, c, tl=15, force_multi=True):
    m, X = sm.build_model(Ic)
    cost = [0.0] * len(m.key)
    cost[X["alpha", c, 1]] = -1.0
    if force_multi:                                   # ưu tiên nhiều pass để có chỗ đột biến
        for i in range(2, Ic.I[c] + 1):
            cost[X["delta", c, i]] = -0.01
    saved = m.cost; m.cost = cost
    h = sm.to_highs(m)
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", tl); h.setOptionValue("mip_rel_gap", 0.5)
    h.run(); m.cost = saved
    if h.getInfo().primal_solution_status != 2:
        return None
    val = np.array(h.getSolution().col_value)[:len(m.key)]
    sol = ic.from_model(Ic, X, val)
    return sol if c in sol else None


def milp_ok(Ic, m, X, sol):
    h = sm.to_highs(m, relax_binaries_fixed=dt.phys_to_fix(Ic, X, sol))
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.run()
    return h.modelStatusToString(h.getModelStatus()) == "Optimal"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("--coils", type=int, default=40); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    I = sm.load_instance(f"{BASE}/{a.name}/{a.name}.dat")
    elig = [c for c in I.C if c not in I.Cstar and any(I.phat[(c, o[0])] < I.I[c] for o in I.opts[c])]
    n37 = sum(max(0, I.I[c] - I.phat[(c, o[0])]) for c in elig for o in I.opts[c])
    print(f"{a.name}: {len(elig)} cuộn có hàng (37) (cuộn chưa xử lý), {n37} hàng (37) (theo từng tốc độ)", flush=True)
    rng.shuffle(elig)
    tab = collections.Counter(); only37 = collections.Counter(); combo = collections.Counter(); disagree = []
    ncoil = 0
    for c in elig:
        if ncoil >= a.coils:
            break
        Ic = sm.subset_instance(I, [c])
        base = one_coil_solution(Ic, c)
        if base is None:
            continue
        V0, _ = ic.check(Ic, base)
        if V0:
            print("  bỏ", c, "nghiệm gốc bị bộ kiểm tra bác:", V0[:2]); continue
        m, X = sm.build_model(Ic)
        if not milp_ok(Ic, m, X, base):
            print("  bỏ", c, "MILP bác nghiệm gốc"); continue
        ncoil += 1
        for o in Ic.opts[c]:
            ln, sp = o[0], o[1]
            ph = Ic.phat[(c, ln)]
            for passes in sorted({1, ph, ph + 1, min(Ic.I[c], ph + 2), Ic.I[c]}):
                if passes < 1 or passes > Ic.I[c]:
                    continue
                s = copy.deepcopy(base)
                s[c]["line"], s[c]["speed"], s[c]["passes"] = ln, sp, passes
                dt.normalize(Ic, c, s[c], rng)
                s[c]["line"], s[c]["speed"] = ln, sp           # normalize có thể đổi line khi chưa cần; ép lại
                V, _ = ic.check(Ic, s)
                ok_chk = not V
                ok_milp = milp_ok(Ic, m, X, s)
                tags = sorted({dt.tag(v) for v in V})
                kind = "pass<=p̂" if passes <= ph else "pass>p̂"
                tab[(kind, ok_chk, ok_milp)] += 1
                combo[(kind, " + ".join(tags) if tags else "(không vi phạm)", ok_milp)] += 1
                if tags == ["R7 số pass > p_hat"]:
                    only37[ok_milp] += 1                       # chỉ vi phạm (37): MILP phải vô nghiệm
                if ok_chk != ok_milp:
                    disagree.append(dict(coil=c, line=ln, speed=sp, passes=passes, p_hat=ph, checker_ok=ok_chk,
                                         milp_ok=ok_milp, tags=tags, msgs=[v[2] for v in V[:3]]))
        print(f"  {ncoil}/{a.coils} cuộn {c} xong; bất đồng tích lũy {len(disagree)}", flush=True)
    res = dict(instance=a.name, coils_tested=ncoil, coils_with_37=len(elig), rows_37=n37,
               table={f"{k[0]} | bộ kiểm tra {'khả thi' if k[1] else 'vi phạm'} | MILP {'khả thi' if k[2] else 'vô nghiệm'}": v
                      for k, v in sorted(tab.items())},
               only_p_hat_violation=dict(milp_infeasible=only37[False], milp_feasible=only37[True]),
               by_violated_rules={f"{k[0]} | {k[1]} | MILP {'khả thi' if k[2] else 'vô nghiệm'}": v for k, v in sorted(combo.items())},
               disagreements=disagree[:25])
    print(json.dumps(res, ensure_ascii=False, indent=1))
    json.dump(res, open(os.path.join(a.out, f"test37_{a.name}.json"), "w"), ensure_ascii=False, indent=1)
