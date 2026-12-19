"""
MILP of Sierra-Paradinas et al. (2024), "On solving the 1.5-dimensional cutting stock problem with
heterogeneous slitting lines allocation in the steel industry", Comput. Ind. Eng. 191:110120.
Equation numbers in comments (1)-(68) refer to that paper.  Re-implementation from the paper text and the
Zenodo .dat files (the authors published no code).  Units: widths in mm, lengths in m, weights in kg,
D_c = density*thickness*1000 so that D_c * W_c * L_c = B_c.
"""
import math
import sys
from types import SimpleNamespace

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ampl_dat import read_dat

INF = float("inf")

# objective weights fixed in the paper (Section 4.2)
S1, S2, S3, S4, S5 = 1.0, 4.0, 10.0, 1.0, 10.0
OM1, OM2, OM3 = 10.0, 1.0, 30.0


# ----------------------------------------------------------------------------- data
def load_instance(path):
    P, S = read_dat(path)
    I = SimpleNamespace()
    I.C = list(S["sCoils"])
    I.O = list(S["sOrders"])
    I.Ostar = set(S["sOrdersMandatory"])
    I.Cstar = set(S["sCoilsNotRewind"])          # processed coils: cannot be rewound (6)
    I.M = list(S["sLines"])
    I.Oc = {c: list(S["sOrdersToCoil"][c]) for c in I.C}
    I.Mc = {c: list(S["sLinesToCoil"][c]) for c in I.C}
    I.W = {c: float(P["pWidthOfCoil"][c]) for c in I.C}
    I.B = {c: float(P["pWeightOfCoil"][c]) for c in I.C}
    I.L = {c: float(P["pLengthOfCoil"][c]) for c in I.C}
    I.Lmin = {c: float(P["pMinimumCutLength"][c]) for c in I.C}   # underline L_c
    I.Lmax = {c: float(P["pMaximumCutLength"][c]) for c in I.C}   # overline L_c
    dens = float(P["pDensity"])
    I.D = {c: dens * float(P["pThicknessOfCoil"][c]) * 1000.0 for c in I.C}
    # pWeightOfCoil is rounded (|D*W*L - B| up to 0.26 kg), while every weight in the model is D*W*x.  The big-M "B_c" of (38)
    # must dominate the heaviest piece set D*W*L, otherwise a whole coil cut without a line (lambda=0, one strip, e.g. the
    # 32 mm processed coils C49-C53 of AS02: D*W*L = 114.9431 > B = 114.94) is infeasible by up to 0.26 kg.
    I.Bw = {c: max(I.B[c], I.D[c] * I.W[c] * I.L[c]) for c in I.C}
    I.J = {c: int(P["pMaximumNumberStrips"][c]) for c in I.C}
    I.I = {c: int(P["pMaximumNumberPassesCoil"][c]) for c in I.C}
    I.phat = {k: int(v) for k, v in P["pMaximumNumberPasses"].items()}
    I.lbar = {k: float(v) for k, v in P["pMaximumLengthSetStrips"].items()}      # (c,m)
    I.llow = {c: float(P["pMinimumCutLengthLines"][c]) for c in I.C}             # per coil
    I.bm = {m: float(v) for m, v in P["pMaximumWeightSetStrips"].items()}
    # valid (line, speed) options per coil: speed available only if it allows >=1 knife
    I.opts = {}
    for c in I.C:
        lst = []
        for m in I.Mc[c]:
            for s in S["sSpeedsOfLine"][m]:
                k = P["pMaximumNumberKnives"].get((c, m, s), 0)
                if k and k > 0:
                    lst.append((m, s, int(k), float(P["pMinimumCuttingWidth"][(c, m, s)]),
                                float(P["pProcessingTime"][(c, m, s)])))
        I.opts[c] = lst
    I.wo = {o: float(P["pWidthOfOrder"][o]) for o in I.O}
    I.bo = {o: float(P["pWeightOfOrder"][o]) for o in I.O}
    I.bobar = {o: float(P["pMaxWeightStrip"][o]) for o in I.O}
    I.uplus = {o: float(P["pPercentageUp"]) * I.bo[o] for o in I.O}
    I.uminus = {o: float(P["pPercentageLow"]) * I.bo[o] for o in I.O}
    I.a = float(P["pMinimumReusableWidth"])      # underline a
    I.bmin = float(P["pMinimumReusableWeight"])  # underline b
    I.r = float(P["pMinimumEdgeTrimTop"])
    assert abs(I.r - float(P["pMinimumEdgeTrimBottom"])) < 1e-9
    I.tbar = float(P["pTimeUsedCrossCut"])
    allw = [o[3] for c in I.C for o in I.opts[c]]
    I.What = max(allw) if allw else 0.0
    I.wlow = {c: (min(o[3] for o in I.opts[c]) if I.opts[c] else 0.0) for c in I.C}
    I.sbar = {c: max(I.a, I.bmin / (I.D[c] * I.Lmin[c])) for c in I.C}
    I.Cm = {m: [c for c in I.C if m in I.Mc[c]] for m in I.M}
    I.order_rank = {o: k for k, o in enumerate(I.O)}
    return I


# ----------------------------------------------------------------------------- generic container
class MIP:
    def __init__(self):
        self.key, self.lb, self.ub, self.integer, self.cost = [], [], [], [], []
        self.idx = {}
        self.rows = []  # (cls, lo, hi, {col: coef})

    def var(self, key, lb=0.0, ub=INF, integer=False, cost=0.0):
        j = len(self.key)
        self.key.append(key)
        self.lb.append(lb)
        self.ub.append(ub)
        self.integer.append(integer)
        self.cost.append(cost)
        self.idx[key] = j
        return j

    def row(self, cls, terms, lo, hi):
        d = {}
        for j, a in terms:
            d[j] = d.get(j, 0.0) + a
        d = {j: a for j, a in d.items() if a != 0.0}
        self.rows.append((cls, lo, hi, d))

    # ---- statistics comparable with the AMPL counts in Table 6
    def stats(self):
        nfix = sum(1 for l, u in zip(self.lb, self.ub) if l == u)
        return dict(vars=len(self.key), binary=sum(self.integer), fixed=nfix,
                    cons=len(self.rows))


# ----------------------------------------------------------------------------- model
def build_model(I, symmetry=False, bigm_weight=True):
    m = MIP()
    v = m.var
    Cs, Os, Ms = I.C, I.O, I.M

    X = {}
    # --------------------------------------------------------------- variables
    for c in Cs:
        J, Ic = I.J[c], I.I[c]
        for j in range(1, J + 1):
            X["alpha", c, j] = v(("alpha", c, j), 0, 1, True)
        X["gT", c] = v(("gT", c), 0, 1, True)
        X["gP", c] = v(("gP", c), 0, 0 if c in I.Cstar else 1, True)        # (6)
        for i in range(1, Ic + 1):
            X["delta", c, i] = v(("delta", c, i), 0, 1, True)
        X["lam", c] = v(("lam", c), 0, 1, True)
        X["tau", c] = v(("tau", c), 0, 0 if J == 1 else 1, True)            # (15)
        X["theta", c] = v(("theta", c), 0, 1, True)
        for o in I.Oc[c]:
            X["phi", o, c] = v(("phi", o, c), 0, 1, True)
            for j in range(1, J + 1):
                X["mu", o, c, j] = v(("mu", o, c, j), 0, 1, True)
                X["v", o, c, j] = v(("v", o, c, j), 0, I.L[c])
                for i in range(1, Ic + 1):
                    X["u", o, c, j, i] = v(("u", o, c, j, i), 0, I.bobar[o])
        for (mm, s, k, w, t) in I.opts[c]:
            X["rho", c, mm, s] = v(("rho", c, mm, s), 0, 1, True)
        X["x", c] = v(("x", c), 0, I.L[c])
        X["y", c] = v(("y", c), 0, I.W[c])
        X["yr", c] = v(("yr", c), 0, I.W[c])
        X["ys", c] = v(("ys", c), 0, I.W[c])
        X["e", c] = v(("e", c), 0, 2 * I.r * I.D[c] * I.L[c])
        for i in range(1, Ic + 1):
            X["xh", c, i] = v(("xh", c, i), 0, I.L[c])
            X["z", c, i] = v(("z", c, i), 0, I.B[c])
            X["zr", c, i] = v(("zr", c, i), 0, I.B[c])
            X["zs", c, i] = v(("zs", c, i), 0, I.B[c])
        for mm in I.Mc[c]:
            X["t", c, mm] = v(("t", c, mm), 0, INF)
    for o in Os:
        X["up", o] = v(("up", o), 0, I.uplus[o])                           # (59)
        X["um", o] = v(("um", o), 0, I.uminus[o] if o in I.Ostar else INF)  # (60),(61)
    X["Cmax"] = v(("Cmax",), 0, INF)

    # --------------------------------------------------------------- objective (1)-(4)
    for c in Cs:
        Ic = I.I[c]
        for i in range(1, Ic + 1):
            m.cost[X["zr", c, i]] += OM1 * S1 * i
            m.cost[X["zs", c, i]] += OM1 * S2 * i
        m.cost[X["alpha", c, 1]] += OM1 * S3 * I.B[c]
        m.cost[X["x", c]] += -OM1 * S3 * I.D[c] * I.W[c]
        for mm in I.Mc[c]:
            m.cost[X["t", c, mm]] += OM2 * S4
    m.cost[X["Cmax"]] += OM2 * S5
    for o in Os:
        m.cost[X["up", o]] += OM3
        if o in I.Ostar:
            m.cost[X["um", o]] += OM3

    r2 = 2 * I.r
    a = lambda c, j: X["alpha", c, j] if j <= I.J[c] else None

    # --------------------------------------------------------------- constraints
    for c in Cs:
        J, Ic = I.J[c], I.I[c]
        Wc, Bc, Lc, Dc = I.W[c], I.B[c], I.L[c], I.D[c]
        al1 = X["alpha", c, 1]
        al2 = X["alpha", c, 2] if J >= 2 else None
        gT, gP, lam, tau, th = X["gT", c], X["gP", c], X["lam", c], X["tau", c], X["theta", c]
        # (5)
        m.row("c5", [(gT, 1), (gP, 1), (al1, -1)], 0, 0)
        # (7)
        for j in range(2, J + 1):
            m.row("c7", [(X["alpha", c, j], 1), (X["alpha", c, j - 1], -1)], -INF, 0)
        # (8)
        m.row("c8", [(X["delta", c, i], 1) for i in range(1, Ic + 1)] + [(al1, -1)], 0, 0)
        # (9)
        if al2 is not None:
            m.row("c9", [(al2, 1), (lam, -1)], -INF, 0)
        # (10)
        m.row("c10", [(gP, 1), (lam, -1)], -INF, 0)
        # (11)
        m.row("c11", [(X["delta", c, i], 1) for i in range(2, Ic + 1)] + [(lam, -1)], -INF, 0)
        # (12)
        t = [(lam, 1), (gP, -1)] + [(X["delta", c, i], -1) for i in range(2, Ic + 1)]
        if al2 is not None:
            t.append((al2, -1))
        m.row("c12", t, -INF, 0)
        # (13)
        m.row("c13", [(lam, 1), (al1, -1)], -INF, 0)
        # (14)
        if al2 is not None:
            m.row("c14", [(X["mu", o, c, 2], 1) for o in I.Oc[c]] + [(tau, 1), (al2, -1)], 0, 0)
        # (16)
        for j in range(1, J + 1):
            if j != 2:
                m.row("c16", [(X["mu", o, c, j], 1) for o in I.Oc[c]] + [(X["alpha", c, j], -1)], 0, 0)
        # (17),(18)
        for o in I.Oc[c]:
            ph = X["phi", o, c]
            for j in range(1, J + 1):
                m.row("c17", [(X["mu", o, c, j], 1), (ph, -1)], -INF, 0)
            m.row("c18", [(ph, 1)] + [(X["mu", o, c, j], -1) for j in range(1, J + 1)], -INF, 0)
        # (19)
        t = [(X["mu", o, c, j], I.wo[o]) for o in I.Oc[c] for j in range(1, J + 1)]
        t += [(X["y", c], 1), (al1, -Wc)]
        if al2 is not None:
            t.append((al2, r2))
        m.row("c19", t, 0, 0)
        # (20)
        m.row("c20", [(X["y", c], 1), (tau, -(Wc - r2 - I.wlow[c]))], -INF, 0)
        # (21)
        m.row("c21a", [(X["x", c], 1), (gT, -Lc), (gP, -I.Lmin[c])], 0, INF)
        m.row("c21b", [(X["x", c], 1), (gT, -Lc), (gP, -I.Lmax[c])], -INF, 0)
        # (22),(23),(26),(27)
        for o in I.Oc[c]:
            for j in range(1, J + 1):
                vv, mu = X["v", o, c, j], X["mu", o, c, j]
                m.row("c22a", [(X["x", c], 1), (vv, -1)], 0, INF)
                m.row("c22b", [(X["x", c], 1), (vv, -1), (mu, Lc)], -INF, Lc)
                m.row("c23a", [(vv, 1), (mu, -I.Lmin[c])], 0, INF)
                m.row("c23b", [(vv, 1), (mu, -Lc)], -INF, 0)
                m.row("c26", [(X["u", o, c, j, i], i) for i in range(1, Ic + 1)] + [(vv, -Dc * I.wo[o])], 0, 0)
                for i in range(1, Ic + 1):
                    m.row("c27", [(X["u", o, c, j, i], 1), (X["delta", c, i], -I.bobar[o])], -INF, 0)
        # (24),(25)
        m.row("c24", [(X["xh", c, i], i) for i in range(1, Ic + 1)] + [(X["x", c], -1)], 0, 0)
        for i in range(1, Ic + 1):
            m.row("c25", [(X["xh", c, i], i), (X["delta", c, i], -Lc)], -INF, 0)
        # (28)
        t = [(X["u", o, c, j, i], i) for o in I.Oc[c] for j in range(1, J + 1) for i in range(1, Ic + 1)]
        t += [(X["z", c, i], i) for i in range(1, Ic + 1)] + [(X["e", c], 1), (X["x", c], -Dc * Wc)]
        m.row("c28", t, 0, 0)
        # (29)
        for i in range(1, Ic + 1):
            m.row("c29", [(X["z", c, i], i), (X["delta", c, i], -Bc)], -INF, 0)
        # (30)-(32)
        m.row("c30", [(X["e", c], 1), (X["x", c], -r2 * Dc)], -INF, 0)
        if al2 is not None:
            m.row("c31", [(X["e", c], 1), (al2, -r2 * Dc * Lc)], -INF, 0)
            m.row("c32", [(X["x", c], r2 * Dc), (X["e", c], -1), (al2, r2 * Dc * Lc)], -INF, r2 * Dc * Lc)
        else:  # alpha_c2 = 0
            m.row("c31", [(X["e", c], 1)], -INF, 0)
        # (33)
        opts = I.opts[c]
        m.row("c33", [(X["rho", c, mm, s], 1) for (mm, s, k, w, tt) in opts] + [(lam, -1)], 0, 0)
        for (mm, s, k, w, tt) in opts:
            rho = X["rho", c, mm, s]
            # (34)
            if k <= J:
                m.row("c34", [(X["alpha", c, k], 1), (rho, 1)], -INF, 1)
            # (36)
            for o in I.Oc[c]:
                if I.wo[o] < w:
                    m.row("c36", [(X["phi", o, c], 1), (rho, 1), (al1, -1)], -INF, 0)
            # (37)
            for i in range(I.phat[(c, mm)] + 1, Ic + 1):
                m.row("c37", [(X["delta", c, i], 1), (rho, 1)], -INF, 1)
        # (35)
        t = [(X["y", c], 1), (tau, -I.What)] + [(X["rho", c, mm, s], -w) for (mm, s, k, w, tt) in opts]
        m.row("c35", t, -I.What, INF)
        # (38)
        t = [(X["u", o, c, j, i], 1) for o in I.Oc[c] for j in range(1, J + 1) for i in range(1, Ic + 1)]
        t += [(X["z", c, i], 1) for i in range(1, Ic + 1)]
        Bw = I.Bw[c] if bigm_weight else Bc           # big-M of (38): see load_instance
        t += [(X["rho", c, mm, s], -I.bm[mm]) for (mm, s, k, w, tt) in opts] + [(lam, Bw)]
        m.row("c38", t, -INF, Bw)
        # (39)
        t = [(X["xh", c, i], 1) for i in range(1, Ic + 1)]
        t += [(X["rho", c, mm, s], -I.lbar[(c, mm)]) for (mm, s, k, w, tt) in opts] + [(lam, Lc)]
        m.row("c39", t, -INF, Lc)
        # (40)
        for mm in I.Mc[c]:
            t = [(X["rho", c, m2, s], I.llow[c]) for (m2, s, k, w, tt) in opts if m2 == mm]
            t += [(X["xh", c, i], -1) for i in range(1, Ic + 1)]
            m.row("c40", t, -INF, 0)
        # (41) and (42): processing times
        t = [(X["t", c, mm], 1) for mm in I.Mc[c]]
        t += [(X["delta", c, i], -I.tbar * (i - 1)) for i in range(1, Ic + 1)] + [(gP, -I.tbar)]
        t += [(X["rho", c, mm, s], -tt) for (mm, s, k, w, tt) in opts]
        m.row("c41", t, 0, 0)
        for mm in I.Mc[c]:
            om = [o for o in opts if o[0] == mm]
            qhat = I.tbar * Ic + (max(o[4] for o in om) if om else 0.0)
            m.row("c42", [(X["t", c, mm], 1)] + [(X["rho", c, mm, s], -qhat) for (m2, s, k, w, tt) in om], -INF, 0)
        # (45)-(51)
        m.row("c45", [(X["y", c], 1), (X["yr", c], -1), (X["ys", c], -1)], 0, 0)
        for i in range(1, Ic + 1):
            m.row("c46", [(X["z", c, i], 1), (X["zr", c, i], -1), (X["zs", c, i], -1)], 0, 0)
        m.row("c47a", [(X["yr", c], 1), (th, -I.a)], 0, INF)
        m.row("c47b", [(X["yr", c], 1), (th, -(Wc - r2 - I.wlow[c]))], -INF, 0)
        m.row("c48", [(X["zr", c, i], 1) for i in range(1, Ic + 1)] + [(th, -I.bmin)], 0, INF)
        m.row("c49", [(X["zr", c, i], i) for i in range(1, Ic + 1)] + [(th, -Bc)], -INF, 0)
        m.row("c50", [(X["ys", c], 1), (th, I.sbar[c])], -INF, I.sbar[c])
        m.row("c51", [(X["zs", c, i], i) for i in range(1, Ic + 1)] + [(th, Bc)], -INF, Bc)

    # (43) makespan
    for mm in Ms:
        m.row("c43", [(X["t", c, mm], 1) for c in I.Cm[mm]] + [(X["Cmax"], -1)], -INF, 0)
    # (44) service level
    for o in Os:
        t = [(X["v", o, c, j], I.D[c] * I.wo[o]) for c in Cs if o in I.Oc[c] for j in range(1, I.J[c] + 1)]
        t += [(X["up", o], -1), (X["um", o], 1)]
        m.row("c44", t, I.bo[o], I.bo[o])

    # (68) symmetry breaking (optional)
    if symmetry:
        for c in Cs:
            J = I.J[c]
            ords = sorted(I.Oc[c], key=lambda o: I.order_rank[o])
            for k, o in enumerate(ords):
                after = ords[k + 1:]
                for j in range(1, J + 1):
                    for jp in range(1, j + 1):
                        t = [(X["mu", o, c, j], 1)] + [(X["mu", o2, c, jp], 1) for o2 in after]
                        m.row("c68", t, -INF, 1)
    return m, X


# ----------------------------------------------------------------------------- solver glue (HiGHS)
def to_highs(m, relax_binaries_fixed=None, elastic=False):
    import highspy
    import numpy as np
    from scipy import sparse

    nvar = len(m.key)
    cost = list(m.cost)
    lb = list(m.lb)
    ub = list(m.ub)
    integ = list(m.integer)
    rows = list(m.rows)
    if relax_binaries_fixed is not None:
        for j, val in relax_binaries_fixed.items():
            lb[j] = ub[j] = val
    if elastic:
        cost = [0.0] * nvar
    r_i, r_j, r_v = [], [], []
    rlo, rhi = [], []
    for ri, (cls, lo, hi, d) in enumerate(rows):
        for j, a in d.items():
            r_i.append(ri)
            r_j.append(j)
            r_v.append(a)
        rlo.append(lo)
        rhi.append(hi)
    ncol = nvar
    if elastic:
        # slack variables on every row (L1 violation), scaled by the row's largest coefficient
        slack_idx = {}
        for ri, (cls, lo, hi, d) in enumerate(rows):
            sc = max(abs(a) for a in d.values()) if d else 1.0
            for sgn in (+1, -1):
                r_i.append(ri)
                r_j.append(ncol)
                r_v.append(sgn)
                cost.append(1.0 / sc)
                lb.append(0.0)
                ub.append(INF)
                integ.append(False)
                slack_idx[(ri, sgn)] = ncol
                ncol += 1
        m._slack_idx = slack_idx
    A = sparse.csr_matrix((r_v, (r_i, r_j)), shape=(len(rows), ncol))
    lp = highspy.HighsLp()
    lp.num_col_ = ncol
    lp.num_row_ = len(rows)
    lp.col_cost_ = np.array(cost, dtype=float)
    lp.col_lower_ = np.array(lb, dtype=float)
    lp.col_upper_ = np.array(ub, dtype=float)
    lp.row_lower_ = np.array(rlo, dtype=float)
    lp.row_upper_ = np.array(rhi, dtype=float)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.start_ = A.indptr.astype(np.int32)
    lp.a_matrix_.index_ = A.indices.astype(np.int32)
    lp.a_matrix_.value_ = A.data.astype(float)
    if any(integ):
        lp.integrality_ = [highspy.HighsVarType.kInteger if f else highspy.HighsVarType.kContinuous for f in integ]
    h = highspy.Highs()
    h.passModel(lp)
    return h


# ----------------------------------------------------------------------------- Gurobi backend
def to_gurobi(m, threads=0, time_limit=3600, gap=1e-4, log=None):
    """Same model through gurobipy (run this on a machine with a Gurobi licence)."""
    import gurobipy as gp
    from gurobipy import GRB
    g = gp.Model("sierra_paradinas")
    if log:
        g.Params.LogFile = log
    g.Params.TimeLimit = time_limit
    g.Params.MIPGap = gap
    if threads:
        g.Params.Threads = threads
    xs = []
    for j in range(len(m.key)):
        xs.append(g.addVar(lb=m.lb[j], ub=(GRB.INFINITY if m.ub[j] == INF else m.ub[j]),
                           obj=m.cost[j], vtype=GRB.BINARY if m.integer[j] else GRB.CONTINUOUS))
    g.update()
    g._rowcls = []          # (constraint, row class, sense) -- used by fixed_lp_gurobi
    for cls, lo, hi, d in m.rows:
        e = gp.LinExpr([a for a in d.values()], [xs[j] for j in d.keys()])
        if lo == hi:
            g._rowcls.append((g.addConstr(e == lo), cls, "="))
        else:
            if lo > -INF:
                g._rowcls.append((g.addConstr(e >= lo), cls, ">"))
            if hi < INF:
                g._rowcls.append((g.addConstr(e <= hi), cls, "<"))
    g.ModelSense = GRB.MINIMIZE
    return g, xs


def fixed_lp_gurobi(m, fix, threads=0, tol=0.3, pen=1e3):
    """Fix the discrete decisions in `fix` ({col: value}) and solve the LP over the continuous variables.
    Safety net only: a penalised slack (<= tol, cost `pen` per unit) is allowed on the big-M rows c27/c38 and is used
    only when needed.  With the (38) big-M taken as D*W*L (see load_instance) none of the 10 Zenodo solutions needs it
    (strict_fixed.py).  Before that fix 7 of them did, because pWeightOfCoil is rounded: a whole coil cut without a line
    has weight D*W*L > B by up to 0.26 kg."""
    import gurobipy as gp
    from gurobipy import GRB
    g, xs = to_gurobi(m, threads=threads, time_limit=GRB.INFINITY, gap=0.0)
    for j, v in fix.items():
        xs[j].lb = xs[j].ub = v
    nslack = 0
    for con, cls, sense in g._rowcls:
        if cls in ("c27", "c38") and sense == "<":
            sv = g.addVar(lb=0.0, ub=tol, obj=pen)
            g.chgCoeff(con, sv, -1.0)
            nslack += 1
    g.Params.OutputFlag = 0
    g.optimize()
    return g, xs, nslack


def subset_instance(I, coils):
    """Small test instance: only the given coils, all compatible orders optional."""
    import copy
    J = copy.copy(I)
    J.C = list(coils)
    J.Oc = {c: I.Oc[c] for c in coils}
    J.O = sorted({o for c in coils for o in I.Oc[c]}, key=lambda o: I.order_rank[o])
    J.Ostar = set()
    J.opts = {c: I.opts[c] for c in coils}
    J.Mc = {c: I.Mc[c] for c in coils}
    J.Cm = {mm: [c for c in coils if mm in I.Mc[c]] for mm in I.M}
    return J
