"""
Second-opinion independent re-implementation of Sierra-Paradinas et al. (2024) MILP (1)-(68).
Built directly from the published PDF equations (1)-(68) without calling sp_model.build_model()
and without adding inferred upper bounds to continuous variables (55), (57), (58), (64)-(67).
Cross-checks:
  1. LP relaxation values of this model vs sp_model.py on PS02, PS04, PS06, PS08, AS02.
  2. Proven integer optima on PS02 and PS04 (gap=0) vs sp_model.py and Table 6.
  3. Two-way consistency between saved 3600s [LB, Z] intervals (results_table6/) and Table 6.
"""
import os, sys, time, json
import numpy as np
import gurobipy as gp
from gurobipy import GRB

SP = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sp_milp")
sys.path.insert(0, SP)
from ampl_dat import read_dat
import sp_model as sm
from check_instances import BASE, T6


def build_clean_gurobi(dat_path, symmetry=True, fix_c38_bigm=True):
    """Build (1)-(68) straight from PDF notation using raw ampl_dat.read_dat."""
    P, S = read_dat(dat_path)

    C = list(S["sCoils"])
    O = list(S["sOrders"])
    O_star = set(S["sOrdersMandatory"])
    C_star = set(S["sCoilsNotRewind"])
    M = list(S["sLines"])
    Oc = {c: list(S["sOrdersToCoil"][c]) for c in C}
    Mc = {c: list(S["sLinesToCoil"][c]) for c in C}
    Cm = {m: [c for c in C if m in Mc[c]] for m in M}
    Sm = {m: list(S["sSpeedsOfLine"][m]) for m in M}

    # Coil parameters
    W = {c: float(P["pWidthOfCoil"][c]) for c in C}
    B = {c: float(P["pWeightOfCoil"][c]) for c in C}
    L = {c: float(P["pLengthOfCoil"][c]) for c in C}
    L_lo = {c: float(P["pMinimumCutLength"][c]) for c in C}
    L_hi = {c: float(P["pMaximumCutLength"][c]) for c in C}
    dens = float(P["pDensity"])
    D = {c: dens * float(P["pThicknessOfCoil"][c]) * 1000.0 for c in C}
    Jc = {c: int(P["pMaximumNumberStrips"][c]) for c in C}
    Ic = {c: int(P["pMaximumNumberPassesCoil"][c]) for c in C}
    p_hat = {k: int(v) for k, v in P["pMaximumNumberPasses"].items()}
    l_hi = {k: float(v) for k, v in P["pMaximumLengthSetStrips"].items()}
    l_lo = {c: float(P["pMinimumCutLengthLines"][c]) for c in C}
    b_bar_m = {m: float(v) for m, v in P["pMaximumWeightSetStrips"].items()}

    # Valid (m, s) pairs for each coil c (where k_hat > 0)
    k_hat = {}
    w_hat = {}
    t_hat = {}
    MS_c = {}
    for c in C:
        pairs = []
        for m in Mc[c]:
            for s in Sm[m]:
                k = int(P["pMaximumNumberKnives"].get((c, m, s), 0))
                if k > 0:
                    pairs.append((m, s))
                    k_hat[(c, m, s)] = k
                    w_hat[(c, m, s)] = float(P["pMinimumCuttingWidth"][(c, m, s)])
                    t_hat[(c, m, s)] = float(P["pProcessingTime"][(c, m, s)])
        MS_c[c] = pairs

    # Order parameters
    w_o = {o: float(P["pWidthOfOrder"][o]) for o in O}
    b_o = {o: float(P["pWeightOfOrder"][o]) for o in O}
    b_bar_o = {o: float(P["pMaxWeightStrip"][o]) for o in O}
    u_bar_up = {o: float(P["pPercentageUp"]) * b_o[o] for o in O}
    u_bar_lo = {o: float(P["pPercentageLow"]) * b_o[o] for o in O}

    # Global operational parameters
    a_lo = float(P["pMinimumReusableWidth"])
    b_lo = float(P["pMinimumReusableWeight"])
    r = float(P["pMinimumEdgeTrimTop"])
    t_bar = float(P["pTimeUsedCrossCut"])
    W_hat = max((w_hat[k] for k in w_hat), default=0.0)
    w_lo = {c: min((w_hat[(c, m, s)] for (m, s) in MS_c[c]), default=0.0) for c in C}
    s_bar = {c: max(a_lo, b_lo / (D[c] * L_lo[c])) for c in C}

    # Weights from Section 4.2
    s1, s2, s3, s4, s5 = 1.0, 4.0, 10.0, 1.0, 10.0
    om1, om2, om3 = 10.0, 1.0, 30.0

    mdl = gp.Model("clean_sp2024")
    mdl.Params.OutputFlag = 0

    # Variables — domains (52)-(67) literally (no extra artificial upper bounds!)
    alpha, gT, gP, delta, lam, tau, theta = {}, {}, {}, {}, {}, {}, {}
    mu, phi, rho = {}, {}, {}
    x, xh, v, u = {}, {}, {}, {}
    y, yr, ys, z, zr, zs, e, t = {}, {}, {}, {}, {}, {}, {}, {}
    up, um = {}, {}

    for c in C:
        gT[c] = mdl.addVar(vtype=GRB.BINARY)
        gP[c] = mdl.addVar(vtype=GRB.BINARY)
        lam[c] = mdl.addVar(vtype=GRB.BINARY)
        tau[c] = mdl.addVar(vtype=GRB.BINARY)
        theta[c] = mdl.addVar(vtype=GRB.BINARY)
        for j in range(1, Jc[c] + 1):
            alpha[c, j] = mdl.addVar(vtype=GRB.BINARY)
        for i in range(1, Ic[c] + 1):
            delta[c, i] = mdl.addVar(vtype=GRB.BINARY)
            xh[c, i] = mdl.addVar(lb=0.0)
            z[c, i] = mdl.addVar(lb=0.0)
            zr[c, i] = mdl.addVar(lb=0.0)
            zs[c, i] = mdl.addVar(lb=0.0)
        for (m, s) in MS_c[c]:
            rho[c, m, s] = mdl.addVar(vtype=GRB.BINARY)
        x[c] = mdl.addVar(lb=0.0)
        y[c] = mdl.addVar(lb=0.0)
        yr[c] = mdl.addVar(lb=0.0)
        ys[c] = mdl.addVar(lb=0.0)
        e[c] = mdl.addVar(lb=0.0)
        for o in Oc[c]:
            phi[o, c] = mdl.addVar(vtype=GRB.BINARY)
            for j in range(1, Jc[c] + 1):
                mu[o, c, j] = mdl.addVar(vtype=GRB.BINARY)
                v[o, c, j] = mdl.addVar(lb=0.0)
                for i in range(1, Ic[c] + 1):
                    u[o, c, j, i] = mdl.addVar(lb=0.0)
        for m in Mc[c]:
            t[c, m] = mdl.addVar(lb=0.0)

    for o in O:
        up[o] = mdl.addVar(lb=0.0, ub=u_bar_up[o])                        # (59)
        um[o] = mdl.addVar(lb=0.0, ub=(u_bar_lo[o] if o in O_star else GRB.INFINITY))  # (60)-(61)
    Cmax = mdl.addVar(lb=0.0)                                             # (67)

    # Objective (1)-(4)
    f1 = (
        s1 * gp.quicksum(i * zr[c, i] for c in C for i in range(1, Ic[c] + 1))
        + s2 * gp.quicksum(i * zs[c, i] for c in C for i in range(1, Ic[c] + 1))
        + s3 * gp.quicksum(B[c] * alpha[c, 1] - D[c] * W[c] * x[c] for c in C)
    )
    f2 = s4 * gp.quicksum(t[c, m] for m in M for c in Cm[m]) + s5 * Cmax
    f3 = gp.quicksum(up[o] for o in O) + gp.quicksum(um[o] for o in O_star)
    mdl.setObjective(om1 * f1 + om2 * f2 + om3 * f3, GRB.MINIMIZE)

    # Constraints (5)-(51)
    for c in C:
        J, I_c = Jc[c], Ic[c]
        al2 = alpha[c, 2] if J >= 2 else 0

        # (5)-(13)
        mdl.addConstr(gT[c] + gP[c] == alpha[c, 1])                       # (5)
        if c in C_star:
            mdl.addConstr(gP[c] == 0)                                     # (6)
        for j in range(2, J + 1):
            mdl.addConstr(alpha[c, j] <= alpha[c, j - 1])                 # (7)
        mdl.addConstr(gp.quicksum(delta[c, i] for i in range(1, I_c + 1)) == alpha[c, 1])  # (8)
        if J >= 2:
            mdl.addConstr(alpha[c, 2] <= lam[c])                          # (9)
        mdl.addConstr(gP[c] <= lam[c])                                    # (10)
        if I_c >= 2:
            mdl.addConstr(gp.quicksum(delta[c, i] for i in range(2, I_c + 1)) <= lam[c])  # (11)
        mdl.addConstr(lam[c] <= al2 + gP[c] + gp.quicksum(delta[c, i] for i in range(2, I_c + 1)))  # (12)
        mdl.addConstr(lam[c] <= alpha[c, 1])                              # (13)

        # (14)-(20)
        if J >= 2:
            mdl.addConstr(gp.quicksum(mu[o, c, 2] for o in Oc[c]) + tau[c] == alpha[c, 2])  # (14)
        else:
            mdl.addConstr(tau[c] == 0)                                    # (15)
        for j in range(1, J + 1):
            if j != 2:
                mdl.addConstr(gp.quicksum(mu[o, c, j] for o in Oc[c]) == alpha[c, j])       # (16)
        for o in Oc[c]:
            for j in range(1, J + 1):
                mdl.addConstr(mu[o, c, j] <= phi[o, c])                   # (17)
            mdl.addConstr(phi[o, c] <= gp.quicksum(mu[o, c, j] for j in range(1, J + 1)))   # (18)
        mdl.addConstr(
            gp.quicksum(w_o[o] * mu[o, c, j] for j in range(1, J + 1) for o in Oc[c])
            + y[c] + 2 * r * al2 == W[c] * alpha[c, 1]
        )                                                                 # (19)
        mdl.addConstr(y[c] <= (W[c] - 2 * r - w_lo[c]) * tau[c])          # (20)

        # (21)
        mdl.addConstr(L[c] * gT[c] + L_lo[c] * gP[c] <= x[c])
        mdl.addConstr(x[c] <= L[c] * gT[c] + L_hi[c] * gP[c])

        # (22)-(25)
        for o in Oc[c]:
            for j in range(1, J + 1):
                mdl.addConstr(0 <= x[c] - v[o, c, j])
                mdl.addConstr(x[c] - v[o, c, j] <= L[c] * (1 - mu[o, c, j]))     # (22)
                mdl.addConstr(L_lo[c] * mu[o, c, j] <= v[o, c, j])
                mdl.addConstr(v[o, c, j] <= L[c] * mu[o, c, j])                  # (23)
        mdl.addConstr(gp.quicksum(i * xh[c, i] for i in range(1, I_c + 1)) == x[c])  # (24)
        for i in range(1, I_c + 1):
            mdl.addConstr(i * xh[c, i] <= L[c] * delta[c, i])                    # (25)

        # (26)-(32)
        for o in Oc[c]:
            for j in range(1, J + 1):
                mdl.addConstr(gp.quicksum(i * u[o, c, j, i] for i in range(1, I_c + 1)) == D[c] * w_o[o] * v[o, c, j])  # (26)
                for i in range(1, I_c + 1):
                    mdl.addConstr(u[o, c, j, i] <= b_bar_o[o] * delta[c, i])     # (27)
        mdl.addConstr(
            gp.quicksum(i * u[o, c, j, i] for i in range(1, I_c + 1) for o in Oc[c] for j in range(1, J + 1))
            + gp.quicksum(i * z[c, i] for i in range(1, I_c + 1))
            + e[c] == D[c] * W[c] * x[c]
        )                                                                        # (28)
        for i in range(1, I_c + 1):
            mdl.addConstr(i * z[c, i] <= B[c] * delta[c, i])                     # (29)
        mdl.addConstr(e[c] <= 2 * r * D[c] * x[c])                               # (30)
        mdl.addConstr(e[c] <= 2 * r * D[c] * L[c] * al2)                         # (31)
        mdl.addConstr(2 * r * D[c] * x[c] - e[c] <= 2 * r * D[c] * L[c] * (1 - al2))  # (32)

        # (33)-(40)
        mdl.addConstr(gp.quicksum(rho[c, m, s] for (m, s) in MS_c[c]) == lam[c]) # (33)
        for (m, s) in MS_c[c]:
            k = k_hat[(c, m, s)]
            if k <= J:
                mdl.addConstr(alpha[c, k] + rho[c, m, s] <= 1)                   # (34)
            for o in Oc[c]:
                if w_o[o] < w_hat[(c, m, s)]:
                    mdl.addConstr(phi[o, c] + rho[c, m, s] <= alpha[c, 1])       # (36)
            for i in range(p_hat[(c, m)] + 1, I_c + 1):
                mdl.addConstr(delta[c, i] + rho[c, m, s] <= 1)                   # (37)
        mdl.addConstr(y[c] >= gp.quicksum(w_hat[(c, m, s)] * rho[c, m, s] for (m, s) in MS_c[c]) - W_hat * (1 - tau[c]))  # (35)

        Bw = max(B[c], D[c] * W[c] * L[c]) if fix_c38_bigm else B[c]
        mdl.addConstr(
            gp.quicksum(u[o, c, j, i] for i in range(1, I_c + 1) for o in Oc[c] for j in range(1, J + 1))
            + gp.quicksum(z[c, i] for i in range(1, I_c + 1))
            <= gp.quicksum(b_bar_m[m] * rho[c, m, s] for (m, s) in MS_c[c]) + Bw * (1 - lam[c])
        )                                                                        # (38)
        mdl.addConstr(
            gp.quicksum(xh[c, i] for i in range(1, I_c + 1))
            <= gp.quicksum(l_hi[(c, m)] * rho[c, m, s] for (m, s) in MS_c[c]) + L[c] * (1 - lam[c])
        )                                                                        # (39)
        for m in Mc[c]:
            mdl.addConstr(
                gp.quicksum(l_lo[c] * rho[c, m, s] for (m2, s) in MS_c[c] if m2 == m)
                <= gp.quicksum(xh[c, i] for i in range(1, I_c + 1))
            )                                                                    # (40)

        # (41)-(42)
        mdl.addConstr(
            gp.quicksum(t[c, m] for m in Mc[c])
            == gp.quicksum(t_bar * (i - 1) * delta[c, i] for i in range(1, I_c + 1))
            + t_bar * gP[c]
            + gp.quicksum(t_hat[(c, m, s)] * rho[c, m, s] for (m, s) in MS_c[c])
        )                                                                        # (41)
        for m in Mc[c]:
            ms_m = [(m2, s) for (m2, s) in MS_c[c] if m2 == m]
            q_hat = t_bar * I_c + (max(t_hat[(c, m2, s)] for (m2, s) in ms_m) if ms_m else 0.0)
            mdl.addConstr(t[c, m] <= q_hat * gp.quicksum(rho[c, m, s] for (m2, s) in ms_m))  # (42)

        # (45)-(51)
        mdl.addConstr(y[c] == yr[c] + ys[c])                                     # (45)
        for i in range(1, I_c + 1):
            mdl.addConstr(z[c, i] == zr[c, i] + zs[c, i])                        # (46)
        mdl.addConstr(a_lo * theta[c] <= yr[c])
        mdl.addConstr(yr[c] <= (W[c] - 2 * r - w_lo[c]) * theta[c])              # (47)
        mdl.addConstr(b_lo * theta[c] <= gp.quicksum(zr[c, i] for i in range(1, I_c + 1)))  # (48)
        mdl.addConstr(gp.quicksum(i * zr[c, i] for i in range(1, I_c + 1)) <= B[c] * theta[c])  # (49)
        mdl.addConstr(ys[c] <= s_bar[c] * (1 - theta[c]))                        # (50)
        mdl.addConstr(gp.quicksum(i * zs[c, i] for i in range(1, I_c + 1)) <= B[c] * (1 - theta[c]))  # (51)

    # (43)
    for m in M:
        mdl.addConstr(gp.quicksum(t[c, m] for c in Cm[m]) <= Cmax)

    # (44)
    for o in O:
        mdl.addConstr(
            gp.quicksum(D[c] * w_o[o] * v[o, c, j] for c in C if o in Oc[c] for j in range(1, Jc[c] + 1))
            - up[o] + um[o] == b_o[o]
        )

    # (68)
    if symmetry:
        rank = {o: idx for idx, o in enumerate(O)}
        for c in C:
            ords = sorted(Oc[c], key=lambda o: rank[o])
            for idx, o in enumerate(ords):
                after = ords[idx + 1:]
                if not after:
                    continue
                for j in range(1, Jc[c] + 1):
                    for jp in range(1, j + 1):
                        mdl.addConstr(mu[o, c, j] + gp.quicksum(mu[o2, c, jp] for o2 in after) <= 1)

    mdl.update()
    return mdl


if __name__ == "__main__":
    print("=== 1. LP RELAXATION CROSS-CHECK: Clean PDF MILP vs sp_model.py ===")
    for name in ["PS02", "PS04", "PS06", "PS08", "AS02"]:
        dat = f"{BASE}/{name}/{name}.dat"
        mc = build_clean_gurobi(dat, symmetry=True)
        lpc = mc.relax()
        lpc.Params.OutputFlag = 0
        lpc.optimize()

        I = sm.load_instance(dat)
        ms, _ = sm.build_model(I, symmetry=True)
        gs, _ = sm.to_gurobi(ms)
        gs.update()
        gs.Params.OutputFlag = 0
        lps = gs.relax()
        lps.Params.OutputFlag = 0
        lps.optimize()
        diff = abs(lpc.ObjVal - lps.ObjVal)
        rel = diff / max(1.0, abs(lpc.ObjVal))
        print(f"  {name}: clean_LP={lpc.ObjVal:.6f} | sp_LP={lps.ObjVal:.6f} | |diff|={diff:.3e} | rel={rel:.3e} | clean_rows={mc.NumConstrs} vs paper={T6[name][1]}")

    print("\n=== 2. INTEGER OPTIMA CROSS-CHECK (gap=0): Clean PDF MILP on PS02 & PS04 ===")
    for name in ["PS02", "PS04"]:
        dat = f"{BASE}/{name}/{name}.dat"
        mc = build_clean_gurobi(dat, symmetry=True)
        mc.Params.MIPGap = 0.0
        mc.Params.Threads = 8
        t0 = time.time()
        mc.optimize()
        el = time.time() - t0
        print(f"  {name}: status={mc.Status} | clean_Z={mc.ObjVal:.4f} | paper_Z={T6[name][5]} | time={el:.2f}s")

    print("\n=== 3. PAPER TABLE 6 DUAL BOUND CONSISTENCY CHECK ON 3600s SOLUTIONS ===")
    for name in ["PS06", "PS08", "PS10", "AS04", "AS06", "AS08"]:
        p = os.path.join(SP, "results_table6", f"{name}_sym_s1.gurobi.json")
        d = json.load(open(p))
        z_paper, gap_paper = T6[name][5], T6[name][6]
        lb_paper = z_paper * (1.0 - gap_paper / 100.0)
        z_ours, lb_ours = d["obj"], d["bound"]
        ok = (z_ours >= lb_paper - 1e-3) and (z_paper >= lb_ours - 1e-3)
        print(f"  {name}: ours=[LB {lb_ours:,.1f}, Z {z_ours:,.1f}] | paper=[LB~{lb_paper:,.1f}, Z {z_paper:,.1f}] | intervals_consistent={ok}")
