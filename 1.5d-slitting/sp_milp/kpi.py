"""KPIs in the format of Table 6 of the paper, computed from a full variable vector of sp_model."""
import numpy as np

def kpi(I, X, val, cost=None):
    g = lambda *k: val[X[k]] if k in X else 0.0
    used = [c for c in I.C if g("alpha", c, 1) > .5]
    Wused = sum(I.B[c] for c in used)
    served = {o: sum(I.D[c] * I.wo[o] * g("v", o, c, j) for c in I.C if o in I.Oc[c] for j in range(1, I.J[c] + 1)) for o in I.O}
    retail = scrap = edge = rolled = 0.0
    cross = 0.0; slits = []; ncoil_rolled = 0; T = 0.0
    for c in used:
        ic = I.I[c]
        retail += sum(i * g("zr", c, i) for i in range(1, ic + 1))
        scrap += sum(i * g("zs", c, i) for i in range(1, ic + 1))
        edge += g("e", c)
        rl = I.B[c] - I.D[c] * I.W[c] * g("x", c)
        if rl > 0.5:
            rolled += rl; ncoil_rolled += 1
        cross += sum((i - 1) * g("delta", c, i) for i in range(1, ic + 1)) + g("gP", c)
        slits.append(sum(g("alpha", c, j) for j in range(1, I.J[c] + 1)))
    T = sum(val[j] for k, j in X.items() if k[0] == "t")
    Cmax = val[X["Cmax"]]
    acc = [100 * served[o] / I.bo[o] for o in I.Ostar] or [0.0]
    Acu = 100 * sum(abs(served[o] - I.bo[o]) for o in I.Ostar) / (sum(I.bo[o] for o in I.Ostar) or 1.0)
    obj = float(sum(c_ * x for c_, x in zip(cost, val[:len(cost)]))) if cost is not None else None
    return dict(coils=len(used), used_w=round(Wused), served=round(sum(served.values())),
                retails=round(retail + rolled), scrap=round(scrap + edge), edge_trim=round(edge),
                rolled_n=ncoil_rolled, rolled_w=round(rolled), cross=round(cross),
                T=round(float(T), 1), Cmax=round(float(Cmax), 1),
                acc_min=round(min(acc)), acc_mean=round(float(np.mean(acc))), acc_max=round(max(acc)),
                Acu=round(float(Acu), 1), obj=None if obj is None else round(obj, 2))

