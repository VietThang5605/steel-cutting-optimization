"""Re-implementation (from secondary descriptions) of the RGR_L1 baseline of Cherri, Arenales & Yanasse (2009),
adapted as in Bressan et al. (2023): one bar length L, unlimited bars, no stock, reuse parameter S = smallest item.

Residual greedy-rounding heuristic, version 1 (patterns sorted by non-increasing LP frequency):
  1. LP relaxation  min sum_p waste_p x_p  s.t.  A x = r  by column generation (initial columns: homogeneous patterns).
  2. Rounding up with a feasibility check (never produce more than the residual demand), only patterns with an
     ACCEPTABLE waste are kept (waste <= w_acc = rho*L, or a usable leftover waste >= S); others stay in the residual.
  3. Update r and repeat from 1 until no pattern is accepted.
  4. Residual problem: exhaustive-repetition FFD_L (FFD pattern; if its waste is undesirable, remove pieces
     one at a time from the largest type downwards and refill with a knapsack, until acceptable).
"""
import math
import numpy as np
import numba as nb
from scipy.optimize import linprog


@nb.njit(cache=True)
def _knap(L, w, v, b):
    n = w.shape[0]
    m = 0
    for i in range(n):
        k = b[i]
        t = 1
        while k > 0:
            m += 1
            k -= min(t, k)
            t <<= 1
    cw = np.empty(m, np.int64); cv = np.empty(m, np.float64); ci = np.empty(m, np.int64); cm = np.empty(m, np.int64)
    j = 0
    for i in range(n):
        k = b[i]
        t = 1
        while k > 0:
            q = min(t, k)
            cw[j] = q * w[i]; cv[j] = q * v[i]; ci[j] = i; cm[j] = q
            j += 1
            k -= q
            t <<= 1
    dp = np.zeros(L + 1)
    tk = np.zeros((m, L + 1), np.uint8)
    for j in range(m):
        wt = cw[j]
        val = cv[j]
        for c in range(L, wt - 1, -1):
            cand = dp[c - wt] + val
            if cand > dp[c] + 1e-9:
                dp[c] = cand
                tk[j, c] = 1
    a = np.zeros(n, np.int64)
    c = L
    for j in range(m - 1, -1, -1):
        if tk[j, c] == 1:
            a[ci[j]] += cm[j]
            c -= cw[j]
    return dp[L], a


def knapsack(cap, l, values, bounds):
    return _knap(int(cap), l, np.asarray(values, np.float64), bounds)


def lp_relaxation(L, l, r, tol=1e-7, max_iter=5000, lp_cost="waste"):
    """min sum c_p x_p, A x = r, x >= 0, column generation. c_p = waste_p ('waste') or 1 ('bars').
    Returns (A, x, iterations)."""
    n = len(l)
    A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = min(L // l[i], r[i])
    seen = {tuple(A[:, j].astype(int)) for j in range(n)}
    it = 0
    while True:
        c = (L - l @ A) if lp_cost == "waste" else np.ones(A.shape[1])
        res = linprog(c, A_eq=A, b_eq=r.astype(float), bounds=(0, None), method="highs")
        if res.status != 0:
            raise RuntimeError("LP failed: " + res.message)
        pi = res.eqlin.marginals
        if lp_cost == "waste":
            best, a = knapsack(L, l, l + pi, r)       # reduced cost = (L - l.a) - pi.a  <  0  <=>  (l+pi).a > L
            if L - best >= -tol or it >= max_iter:
                break
        else:
            best, a = knapsack(L, l, pi, r)           # reduced cost = 1 - pi.a  <  0  <=>  pi.a > 1
            if 1 - best >= -tol or it >= max_iter:
                break
        key = tuple(a)
        if key in seen:
            break
        seen.add(key)
        A = np.column_stack([A, a.astype(float)])
        it += 1
    return A, res.x, it


def merge_items(l, d):
    agg = {}
    for li, di in zip(l, d):
        agg[li] = agg.get(li, 0) + di
    ls = sorted(agg, reverse=True)
    return np.array(ls, np.int64), np.array([agg[x] for x in ls], np.int64)


def rgrl1(L, l, d, rho=0.005, accept_retail=True, S=None, lp_rounds=10**9, lp_cost="waste", round_mode="ceil", finish="ffd_l"):
    """Returns list of (pattern a (int array over merged items), copies) and the merged (l, d)."""
    l, d = merge_items(l, d)
    S = int(l.min()) if S is None else S
    wacc = rho * L

    def acceptable(w):
        return (w <= wacc) or (accept_retail and w >= S)

    r = d.copy()
    out = []
    stats = dict(lp_rounds=0, cg_iters=0, rounded=0)
    # ---- phase 1: LP + rounding, repeated
    while r.sum() > 0 and stats["lp_rounds"] < lp_rounds:
        idx = np.nonzero(r > 0)[0]
        li, ri = l[idx], r[idx]
        A, x, it = lp_relaxation(L, li, ri, lp_cost=lp_cost)
        stats["lp_rounds"] += 1; stats["cg_iters"] += it
        order = np.argsort(-x, kind="stable")
        rem = ri.copy()
        got = 0
        for p in order:
            if x[p] < 1e-9:
                break
            a = A[:, p].astype(np.int64)
            nz = a > 0
            y = min(int(math.ceil(x[p] - 1e-9)) if round_mode == "ceil" else int(math.floor(x[p] + 1e-9)), int((rem[nz] // a[nz]).min()))
            if y <= 0:
                continue
            w = L - int(li @ a)
            if not acceptable(w):
                continue
            rem = rem - y * a
            full = np.zeros(len(l), np.int64); full[idx] = a
            out.append((full, y)); got += y
        stats["rounded"] += got
        if got == 0:
            break
        r[idx] = rem
    # ---- phase 2: residual problem with FFD_L (exhaustive repetition)
    n = len(l)
    lf = l.astype(np.float64)
    while r.sum() > 0:
        a = np.zeros(n, np.int64)
        cap = L
        for i in range(n):
            if r[i] > 0 and cap >= l[i]:
                k = min(cap // l[i], r[i]); a[i] = k; cap -= k * l[i]
        if finish == "ffd_l" and not acceptable(cap):
            kept = a.copy()
            types = [i for i in range(n) if a[i] > 0]
            pos = 0
            done = None
            while kept.sum() > 0:
                while kept[types[pos % len(types)]] == 0:
                    pos += 1
                i = types[pos % len(types)]; pos += 1
                kept[i] -= 1
                capf = L - int(l @ kept)
                _, fill = knapsack(capf, l, lf, r - kept)
                cand = kept + fill
                if acceptable(L - int(l @ cand)):
                    done = cand
                    break
            if done is None:
                _, done = knapsack(L, l, lf, r)
            a = done
        nz = a > 0
        f = int((r[nz] // a[nz]).min())
        out.append((a, f))
        r = r - f * a
    return out, (l, d), stats


def evaluate(L, out, ld, S=None):
    l, d = ld
    S = int(l.min()) if S is None else S
    prod = np.zeros(len(l), np.int64)
    bars = 0; loss = 0; left = 0; ok = True
    for a, f in out:
        used = int(l @ a)
        ok &= used <= L
        prod += f * a
        w = L - used
        bars += f
        if w < S:
            loss += f * w
        else:
            left += f * w
    ok &= bool(np.array_equal(prod, d))
    lb = math.ceil(int(l @ d) / L)
    return dict(bars=bars, loss=loss, leftover=left, lb=lb, valid=bool(ok))
