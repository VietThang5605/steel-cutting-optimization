"""Load the Zenodo solution files of an instance and turn them into discrete-variable values of sp_model."""
import io
import pandas as pd

def _rd(path):
    lines = open(path, encoding="utf-8").read().splitlines()[1:]
    return pd.read_csv(io.StringIO("\n".join(lines)), sep="\t")

def load_zenodo(d, name):
    return dict(
        coils=_rd(f"{d}/{name}_coils_results.tab"),
        orders=_rd(f"{d}/{name}_orders_results.tab"),
        cl=_rd(f"{d}/{name}_coils_lines_results.tab"),
        cs=_rd(f"{d}/{name}_coils_strip_results.tab"),
        ocs=_rd(f"{d}/{name}_orders_coils_strips_results.tab"),
    )

def discrete_values(I, X, Z):
    """returns {column index: value} for all binary variables"""
    fix = {}
    co = Z["coils"].set_index("name")
    asg = Z["cl"][Z["cl"].assignLine > 0.5]
    line_of = {r.coil: (r.line, r.speed) for r in asg.itertuples()}
    a = Z["ocs"][Z["ocs"].assignStrip > 0.5]
    strips = {}
    for r in a.itertuples():
        strips.setdefault(r.coil, []).append((r.order, int(r.strip)))
    phi = {(r.orderId, r.coilId) for r in Z["cs"].itertuples() if r.assign > 0.5}
    for c in I.C:
        row = co.loc[c]
        used = int(round(row.usedCoil))
        gP = int(round(row.rolledUp))
        tau = int(round(row.ifLeftsStrip))
        theta = 1 if row.widthReuLefts > 1e-9 else 0
        S = strips.get(c, [])
        smax = max([j for (_, j) in S], default=0)
        if tau:
            smax = max(smax, 2)
        for j in range(1, I.J[c] + 1):
            fix[X["alpha", c, j]] = 1 if (used and j <= smax) else 0
        fix[X["gP", c]] = gP
        fix[X["gT", c]] = used - gP
        npass = int(round(row.nCrossCuts)) + 1 if used else 0
        for i in range(1, I.I[c] + 1):
            fix[X["delta", c, i]] = 1 if (used and i == npass) else 0
        fix[X["lam", c]] = 1 if c in line_of else 0
        fix[X["tau", c]] = tau
        fix[X["theta", c]] = theta
        for (m_, s_, k, w, t) in I.opts[c]:
            fix[X["rho", c, m_, s_]] = 1 if line_of.get(c) == (m_, s_) else 0
        for o in I.Oc[c]:
            fix[X["phi", o, c]] = 1 if (o, c) in phi else 0
            for j in range(1, I.J[c] + 1):
                fix[X["mu", o, c, j]] = 1 if (o, j) in S else 0
    return fix
