"""Differential test: MILP (quyết định rời rạc + độ dài x cố định, giải LP phần còn lại) so với bộ kiểm tra độc lập
trên nhiều "nghiệm đột biến" sinh từ nghiệm Zenodo.  Hai bên phải luôn đồng ý về khả thi / không khả thi.
  MILP khả thi nhưng bộ kiểm tra báo vi phạm  -> MILP có thể quá lỏng (hoặc bộ kiểm tra quá chặt)
  MILP vô nghiệm nhưng bộ kiểm tra chấp nhận  -> MILP có thể quá chặt (hoặc bộ kiểm tra quá lỏng)
usage: diff_test.py NAME [--n 400] [--seed 1]"""
import argparse, collections, copy, json, os, random, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm, zen_sol as zs, indep_check as ic
from check_instances import BASE


def tag(v):
    rule, who, msg = v
    if rule == "R7":
        for k, t in (("p_hat", "R7 số pass > p_hat"), ("l_max", "R7 độ dài pass > l_max"), ("l_min", "R7 độ dài pass < l_min"),
                     ("I_c", "R7 số pass ngoài [1,I_c]")):
            if k in msg:
                return t
    if rule == "R8":
        return "R8 khối lượng một pass > b_m" if "một pass" in msg else "R8 mảnh dải > b̄_o"
    if rule == "R4":
        for k, t in (("dao", "R4 số dao"), ("min cắt", "R4 bề rộng tối thiểu")):
            if k in msg:
                return t
    if rule == "R6":
        return "R6 độ dài dùng / cuộn đã xử lý"
    return rule


def normalize(I, c, s, rng):
    """đặt lại bề rộng dải thừa cho khớp, và chỉ gán line khi cuộn cần qua line"""
    W, r = I.W[c], I.r
    sw = sum(I.wo[o] for o in s["strips"])
    if len(s["strips"]) >= 2:
        y = W - sw - 2 * r
    else:
        rest = W - sw
        y = rest - 2 * r if rest > 0.05 else 0.0
    s["leftover"] = y if y > 0.05 else (0.0 if y > -0.05 else y)   # y âm => vi phạm bề rộng, giữ nguyên để cả hai bên thấy
    n = len(s["strips"]) + (1 if s["leftover"] > 0.05 else 0)
    full = abs(s["x"] - I.L[c]) <= 1e-4 * I.L[c]
    needs = n >= 2 or (not full) or s["passes"] >= 2
    if needs and s["line"] is None and I.opts[c]:
        _, _, _, _, _ = I.opts[c][0]
        o = rng.choice(I.opts[c]); s["line"], s["speed"] = o[0], o[1]
    if not needs:
        s["line"] = s["speed"] = None


def phys_to_fix(I, X, sol):
    fix = {}
    for c in I.C:
        J, Ic = I.J[c], I.I[c]
        s = sol.get(c)
        used = s is not None
        strips = s["strips"] if used else []
        y = s["leftover"] if used else 0.0
        has_lo = used and y > 0.05
        n = len(strips) + (1 if has_lo else 0)
        slots = {}
        js = [j for j in range(1, max(n, 1) + 1) if not (has_lo and j == 2)]
        for o, j in zip(strips, js):
            slots[j] = o
        for j in range(1, J + 1):
            fix[X["alpha", c, j]] = 1 if (used and j <= n) else 0
        full = used and abs(s["x"] - I.L[c]) <= 1e-4 * I.L[c]
        fix[X["gT", c]] = 1 if full else 0
        fix[X["gP", c]] = 1 if (used and not full) else 0
        passes = s["passes"] if used else 0
        for i in range(1, Ic + 1):
            fix[X["delta", c, i]] = 1 if (used and i == passes) else 0
        needs = used and (n >= 2 or not full or passes >= 2)
        fix[X["lam", c]] = 1 if needs else 0
        fix[X["tau", c]] = 1 if has_lo else 0
        theta = 0
        if has_lo:
            z = I.D[c] * y * s["x"] / max(passes, 1)
            theta = 1 if (y >= I.a - 0.05 and z >= I.bmin - 0.2 and y <= I.W[c] - 2 * I.r - I.wlow[c] + 0.05) else 0
        fix[X["theta", c]] = theta
        for (m_, sp_, k, w, t) in I.opts[c]:
            fix[X["rho", c, m_, sp_]] = 1 if (used and s["line"] == m_ and s["speed"] == sp_) else 0
        for o in I.Oc[c]:
            fix[X["phi", o, c]] = 1 if o in strips else 0
            for j in range(1, J + 1):
                fix[X["mu", o, c, j]] = 1 if slots.get(j) == o else 0
        fix[X["x", c]] = float(s["x"]) if used else 0.0
    return fix


def mutate(I, sol, c, kind, rng):
    s = sol[c]
    L = I.L[c]
    if kind == "pass+1":
        s["passes"] += 1
    elif kind == "pass-1":
        if s["passes"] <= 1: return False
        s["passes"] -= 1
    elif kind == "line":
        if not I.opts[c]: return False
        o = rng.choice(I.opts[c]); s["line"], s["speed"] = o[0], o[1]
    elif kind == "x":
        full = abs(s["x"] - L) <= 1e-4 * L
        if I.Lmax[c] <= I.Lmin[c] + 1e-9 and not full: return False
        s["x"] = L if not full and rng.random() < 0.5 else rng.uniform(I.Lmin[c] * 0.8, min(L, I.Lmax[c] * 1.15))
    elif kind == "x_edge":     # sát hai biên L_min / L_max
        s["x"] = rng.choice([I.Lmin[c], I.Lmax[c]]) * rng.choice([0.999, 1.001])
    elif kind == "drop":
        if len(s["strips"]) < 2: return False
        s["strips"].pop(rng.randrange(len(s["strips"])))
    elif kind == "add":
        cand = [o for o in I.Oc[c] if I.wo[o] <= I.W[c] - sum(I.wo[q] for q in s["strips"]) - 2 * I.r]
        if not cand or len(s["strips"]) + 1 >= I.J[c]: return False
        s["strips"].append(rng.choice(cand))
    elif kind == "swap":
        cand = [o for o in I.Oc[c] if o not in s["strips"]]
        if not cand: return False
        s["strips"][rng.randrange(len(s["strips"]))] = rng.choice(cand)
    elif kind == "pass_to_phat1":      # đặt số pass = p_hat + 1 của line đang dùng (vi phạm (37) nếu p_hat < I_c)
        m_ = s["line"] or (rng.choice(I.opts[c])[0] if I.opts[c] else None)
        if m_ is None or (c, m_) not in I.phat or I.phat[(c, m_)] >= I.I[c]: return False
        if s["line"] is None:
            o = [q for q in I.opts[c] if q[0] == m_][0]; s["line"], s["speed"] = o[0], o[1]
        s["passes"] = I.phat[(c, m_)] + 1
    elif kind == "line_phat_low":       # chuyển sang line có p_hat nhỏ hơn số pass hiện tại
        cand = [q for q in I.opts[c] if I.phat[(c, q[0])] < s["passes"]]
        if not cand: return False
        o = rng.choice(cand); s["line"], s["speed"] = o[0], o[1]
    elif kind == "pass_phat":           # đúng bằng p_hat: phải khả thi về (37)
        m_ = s["line"]
        if m_ is None or I.phat[(c, m_)] < 1: return False
        s["passes"] = I.phat[(c, m_)]
    else:
        raise ValueError(kind)
    normalize(I, c, s, rng)
    return True


KINDS = ["pass+1", "pass-1", "line", "x", "x_edge", "drop", "add", "swap"] + ["pass_to_phat1"] * 6 + ["line_phat_low"] * 6 + ["pass_phat"] * 3

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("name"); ap.add_argument("--n", type=int, default=400); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=".")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    I = sm.load_instance(f"{BASE}/{a.name}/{a.name}.dat")
    Z = zs.load_zenodo(f"{BASE}/{a.name}", a.name)
    base = ic.from_zenodo(I, Z)
    m, X = sm.build_model(I)
    # mốc: nghiệm gốc phải khả thi ở cả hai bên
    def milp_status(sol):
        h = sm.to_highs(m, relax_binaries_fixed=phys_to_fix(I, X, sol))
        h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.run()
        st = h.modelStatusToString(h.getModelStatus())
        return st, (np.array(h.getSolution().col_value) if st == "Optimal" else None)
    st0, v0 = milp_status(base)
    V0, i0 = ic.check(I, base)
    print(a.name, "nghiệm gốc: MILP", st0, "| bộ kiểm tra: vi phạm", len(V0), flush=True)
    used = list(base)
    agree = collections.Counter(); disagree = []
    rule_tab = collections.defaultdict(lambda: [0, 0, 0])   # tag -> [mutant bị bắt, MILP cũng vô nghiệm, MILP lại khả thi]
    max_dz = 0.0; n_both_ok = 0
    done = 0; tries = 0
    while done < a.n and tries < 20 * a.n:
        tries += 1
        sol = copy.deepcopy(base)
        c = rng.choice(used)
        kind = rng.choice(KINDS)
        if not mutate(I, sol, c, kind, rng):
            continue
        V, info = ic.check(I, sol)
        st, val = milp_status(sol)
        chk_ok = not V; milp_ok = st == "Optimal"
        done += 1
        agree[(chk_ok, milp_ok)] += 1
        tags = sorted({tag(v) for v in V})
        for t in tags:
            rule_tab[t][0] += 1
            rule_tab[t][1 if not milp_ok else 2] += 1
        if chk_ok and milp_ok:
            n_both_ok += 1
            import kpi
            zm = float(np.dot(m.cost, val[:len(m.cost)]))
            max_dz = max(max_dz, abs(zm - info["Z"]))
        if chk_ok != milp_ok:
            disagree.append(dict(coil=c, kind=kind, checker_ok=chk_ok, milp=st, tags=tags,
                                 msgs=[v[2] for v in V[:3]]))
    res = dict(instance=a.name, n_mutants=done, base_milp=st0, base_checker_violations=len(V0),
               both_feasible=agree[(True, True)], both_infeasible=agree[(False, False)],
               checker_ok_milp_infeasible=agree[(True, False)], checker_violation_milp_feasible=agree[(False, True)],
               max_abs_Z_diff_when_both_feasible=round(max_dz, 4),
               per_rule={t: dict(mutants_flagged=v[0], milp_also_infeasible=v[1], milp_feasible_anyway=v[2]) for t, v in sorted(rule_tab.items())},
               disagreements=disagree[:25])
    print(json.dumps(res, ensure_ascii=False, indent=1))
    json.dump(res, open(os.path.join(a.out, f"difftest_targeted_{a.name}.json"), "w"), ensure_ascii=False, indent=1)
