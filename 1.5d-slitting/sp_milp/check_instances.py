"""Integrity checks for the 12 Zenodo instances (data files and solution files) against Table 6 of the paper."""
import sys, io, json, math, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, numpy as np
from ampl_dat import read_dat
BASE = os.environ.get("SP_DATASETS") or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "datasets")

# Table 6 (paper): coils, cons, vars, binaries, time, Z, gap, used#, usedW, served, retails, scrap, slit, cross, T, Cmax, acc min/mean/max, Acu
T6 = {
 "AS02": (935,524571,125193,48415,1331,1866610,0.0,35,295988,218752,74639,2597,6,6,331,108,85,101,109,2.0),
 "AS04": (798,431955,119272,45749,3600,685284,19.3,39,318145,259636,54740,3769,8,8,410,130,89,100,116,1.3),
 "AS06": (1136,1110335,329016,82446,3600,1192436,39.6,62,462660,369632,87309,5719,7,20,770,216,86,100,115,2.4),
 "AS08": (1579,886493,224212,81118,3600,1346256,5.3,70,548754,449354,92459,6941,7,23,854,214,87,101,115,2.6),
 "AS10": (1690,1243676,326788,98853,3600,None,None,None,None,None,None,None,None,None,None,None,None,None,None,None),
 "AS12": (1783,1549540,383708,114482,3600,None,None,None,None,None,None,None,None,None,None,None,None,None,None,None),
 "PS02": (117,43430,11865,5000,39,1218442,0.0,25,316753,218563,94549,3641,6,13,453,144,88,100,115,3.6),
 "PS04": (129,44409,13196,5145,21,981550,0.0,25,241518,159815,78581,3122,8,15,477,149,80,100,113,3.6),
 "PS06": (175,114551,33310,11373,3600,1502368,10.8,52,547830,435416,106934,5480,7,17,713,229,80,101,115,3.0),
 "PS08": (196,225136,73766,14983,3600,1860073,2.9,42,492277,339768,147338,5171,8,24,801,216,81,101,118,3.5),
 "PS10": (223,353968,96182,22060,3600,1857757,28.8,60,735519,600413,128250,6856,8,37,1238,398,81,101,118,3.1),
 "PS12": (222,140138,38918,12644,3600,2344594,0.0,53,597331,403353,188737,5241,7,27,910,286,80,101,117,3.9),
}
def rd(path):
    return pd.read_csv(io.StringIO("\n".join(open(path, encoding="utf-8").read().splitlines()[1:])), sep="\t")

def dims(P, S):
    """analytic variable counts of my formulation (same as sp_model.build_model without building rows)"""
    C = S["sCoils"]; J = P["pMaximumNumberStrips"]; I = P["pMaximumNumberPassesCoil"]
    Oc = S["sOrdersToCoil"]
    nal = sum(J[c] for c in C); nmu = sum(len(Oc[c]) * J[c] for c in C); nphi = sum(len(Oc[c]) for c in C)
    nde = sum(I[c] for c in C); nrho = sum(1 for k, v in P["pMaximumNumberKnives"].items() if v > 0)
    nu = sum(len(Oc[c]) * J[c] * I[c] for c in C)
    nbin = nal + nmu + nphi + nde + nrho + 5 * len(C)
    ncont = nmu + nu + 5 * len(C) + 4 * sum(I[c] for c in C) + sum(len(S["sLinesToCoil"][c]) for c in C) + 2 * len(S["sOrders"]) + 1
    return nbin + ncont, nbin, nmu, nu

def check(name):
    d = f"{BASE}/{name}"
    out = {"instance": name, "problems": [], "notes": []}
    P, S = read_dat(f"{d}/{name}.dat")
    C, O, M = S["sCoils"], S["sOrders"], S["sLines"]
    out["n"] = dict(coils=len(C), orders=len(O), mandatory=len(S["sOrdersMandatory"]), lines=len(M),
                    notrewind=len(S["sCoilsNotRewind"]))
    prob = out["problems"]
    # --- required parameters / sets of the readme
    need_p = ["pWidthOfOrder","pWeightOfOrder","pMaxWeightStrip","pMinWeightStrip","pPercentageLow","pPercentageUp",
              "pMaximumWeightSetStrips","pWidthOfCoil","pWeightOfCoil","pLengthOfCoil","pMinimumCutLength","pMaximumCutLength",
              "pInverseRewindingSpeed","pMinimumCutLengthLines","pDensity","pThicknessOfCoil","pMaximumLengthSetStrips",
              "pMaximumNumberPasses","pMaximumNumberPassesCoil","pMaximumNumberStrips","pMaximumNumberKnives",
              "pMinimumCuttingWidth","pProcessingTime","pLessRestrictedLineSpeed","pMinimumEdgeTrimTop","pTimeUsedCrossCut",
              "pMinimumEdgeTrimBottom","pMinimumReusableWidth","pMinimumReusableWeight"]
    need_s = ["sOrders","sOrdersMandatory","sLines","sSpeedsOfLine","sCoils","sCoilsNotRewind","sCoilsToOrder","sOrdersToCoil","sLinesToCoil"]
    for k in need_p:
        if k not in P: prob.append(f"missing param {k}")
    for k in need_s:
        if k not in S: prob.append(f"missing set {k}")
    if prob: return out
    extra = set(P) - set(need_p); extra_s = set(S) - set(need_s)
    if extra or extra_s: out["notes"].append(f"extra items: {sorted(extra|extra_s)}")
    # --- completeness of indexed params (every key present, no NaN, no negative)
    for k in ["pWidthOfCoil","pWeightOfCoil","pLengthOfCoil","pMinimumCutLength","pMaximumCutLength","pThicknessOfCoil",
              "pMaximumNumberStrips","pMaximumNumberPassesCoil","pMinimumCutLengthLines"]:
        miss = [c for c in C if c not in P[k]]
        if miss: prob.append(f"{k}: missing for {len(miss)} coils e.g. {miss[:3]}")
    for k in ["pWidthOfOrder","pWeightOfOrder","pMaxWeightStrip","pMinWeightStrip"]:
        miss = [o for o in O if o not in P[k]]
        if miss: prob.append(f"{k}: missing for {len(miss)} orders")
    for k, v in P.items():
        if isinstance(v, dict):
            bad = [kk for kk, vv in v.items() if not isinstance(vv, (int, float)) or (isinstance(vv, float) and math.isnan(vv)) or vv < 0]
            if bad: prob.append(f"{k}: {len(bad)} non-numeric/negative values e.g. {bad[:2]}")
    # --- compatibility sets symmetric
    OC, CO, LC = S["sOrdersToCoil"], S["sCoilsToOrder"], S["sLinesToCoil"]
    asym = sum(1 for c in C for o in O if (o in OC.get(c, [])) != (c in CO.get(o, [])))
    if asym: prob.append(f"sOrdersToCoil / sCoilsToOrder asymmetric in {asym} pairs")
    if not set(S["sOrdersMandatory"]) <= set(O): prob.append("mandatory orders not subset of orders")
    if not set(S["sCoilsNotRewind"]) <= set(C): prob.append("sCoilsNotRewind not subset of coils")
    # --- weight identity B = D*W*L
    dens = P["pDensity"]; bad = 0; worst = 0
    for c in C:
        B = dens * P["pThicknessOfCoil"][c] * 1000 * P["pWidthOfCoil"][c] * P["pLengthOfCoil"][c]
        r = abs(B - P["pWeightOfCoil"][c]) / P["pWeightOfCoil"][c]; worst = max(worst, r); bad += r > 1e-3
    if bad: prob.append(f"B != D*W*L (rel>1e-3) for {bad} coils, worst {worst:.3g}")
    out["B_eq_DWL_worst_rel_err"] = worst
    # --- speeds/knives/options and basic feasibility facts
    kn, mw = P["pMaximumNumberKnives"], P["pMinimumCuttingWidth"]
    noopt = [c for c in C if not any(kn.get((c, m, s), 0) > 0 for m in LC[c] for s in S["sSpeedsOfLine"][m])]
    out["coils_without_any_valid_line_speed"] = len(noopt)
    if any(c not in LC or not LC[c] for c in C): out["notes"].append("some coils have no compatible lines")
    ordless = [o for o in O if not CO.get(o)]
    mand_noc = [o for o in ordless if o in S["sOrdersMandatory"]]
    if mand_noc: prob.append(f"{len(mand_noc)} mandatory orders have no compatible coil")
    out["orders_without_compatible_coil"] = len(ordless)
    J, I = P["pMaximumNumberStrips"], P["pMaximumNumberPassesCoil"]
    p = P["pMaximumNumberPasses"]
    out["J_max"] = max(J.values()); out["I_max"] = max(I.values())
    out["coils_with_no_compatible_line"] = sum(1 for c in C if not LC[c])
    out["I_lt_maxphat_coils"] = sum(1 for c in C if LC[c] and I[c] < max(p[(c, m)] for m in LC[c]))
    out["Lmin_gt_L"] = sum(1 for c in C if P["pMinimumCutLength"][c] > P["pLengthOfCoil"][c])
    out["Lmax_gt_L"] = sum(1 for c in C if P["pMaximumCutLength"][c] > P["pLengthOfCoil"][c])
    out["W_lt_order_width_only"] = sum(1 for c in C if all(P["pWidthOfOrder"][o] > P["pWidthOfCoil"][c] for o in OC[c])) if all(OC[c] for c in C) else None
    # served-able demand: mandatory demand vs. total weight of compatible coils (crude)
    nv, nb, nmu, nu = dims(P, S)
    out["dims_mine"] = dict(vars=nv, binary=nb, mu=nmu, u=nu)
    t6 = T6[name]
    out["dims_paper"] = dict(cons=t6[1], vars=t6[2], binary=t6[3], coils=t6[0])
    out["vars_diff_vs_paper"] = nv - t6[2]; out["binary_diff_vs_paper"] = nb - t6[3]
    if t6[0] != len(C): prob.append(f"coil count {len(C)} != Table 6 {t6[0]}")
    # --- solution files
    co, oo, cl = rd(f"{d}/{name}_coils_results.tab"), rd(f"{d}/{name}_orders_results.tab"), rd(f"{d}/{name}_coils_lines_results.tab")
    cs, ocs = rd(f"{d}/{name}_coils_strip_results.tab"), rd(f"{d}/{name}_orders_coils_strips_results.tab")
    out["files_rows"] = dict(coils=len(co), orders=len(oo), coils_lines=len(cl), coils_strip=len(cs), orders_coils_strips=len(ocs))
    if set(co["name"]) != set(C): prob.append("coils_results names differ from .dat coils")
    if set(oo["name"]) != set(O): prob.append("orders_results names differ from .dat orders")
    nused = int(co.usedCoil.sum())
    out["solution_used_coils"] = nused
    if nused == 0:
        prob.append("solution files contain NO used coil (empty solution)")
        return out
    # recompute Table-6 KPIs from the .tab files
    usedW = sum(P['pWeightOfCoil'][c] for c in co[co.usedCoil == 1]['name'])
    served = oo.servedWeight.sum()
    nonre_w = (co.leftsWeight * np.where(co.unUsedWidth > 0, co.widthNonReuLefts / co.unUsedWidth.replace(0, np.nan), 0).astype(float)).fillna(0).sum()
    retails = co.leftsWeight.sum() - nonre_w + co.rolledWeight.sum()
    scrap = co.scrapWeight.sum() + nonre_w
    cross = co.nCrossCuts.sum()
    asg = cl[cl.assignLine == 1]
    T = asg.coilProccesTimeLine.sum() if "coilProccesTimeLine" in asg else asg.iloc[:, -1].sum()
    Cmax = asg.groupby("line").apply(lambda g: g.iloc[:, -1].sum()).max()
    mand = [o for o in O if o in S["sOrdersMandatory"]]
    sv = oo.set_index("name").servedWeight; bo = pd.Series({o: P["pWeightOfOrder"][o] for o in O})
    acc = 100 * sv[mand] / bo[mand]
    acc_file = 100 * oo.set_index('name').accuracy[mand]
    Acu = 100 * (sv[mand] - bo[mand]).abs().sum() / bo[mand].sum()
    out["tab_kpis"] = dict(used=nused, usedW=round(usedW), served=round(served), retails=round(retails), scrap=round(scrap),
                           cross=int(cross), T=round(float(T), 1), Cmax=round(float(Cmax), 1),
                           acc=[round(acc.min()), round(acc.mean()), round(acc.max())], acc_mean_file=round(acc_file.mean(),1), acc_mean_exact=round(acc.mean(),2), Acu=round(float(Acu), 1))
    if t6[7] is not None:
        ref = dict(used=t6[7], usedW=t6[8], served=t6[9], retails=t6[10], scrap=t6[11], cross=t6[13], T=t6[14], Cmax=t6[15],
                   acc=[t6[16], t6[17], t6[18]], Acu=t6[19])
        out["table6_kpis"] = ref
        diffs = {k: (out["tab_kpis"][k], ref[k]) for k in ref if (out["tab_kpis"][k] != ref[k] if k in ("acc",) else abs(out["tab_kpis"][k] - ref[k]) > (0.5 if k not in ("usedW","served","retails","scrap") else 2.5))}
        out["kpi_diffs_vs_table6"] = diffs
    return out

if __name__ == "__main__":
    names = sys.argv[1:] or list(T6)
    res = [check(n) for n in names]
    os.makedirs("results", exist_ok=True)
    json.dump(res, open("results/check_instances.json", "w"), indent=1, default=float)
    for r in res:
        print("==", r["instance"], r["n"] if "n" in r else "")
        print("  problems:", r["problems"] or "none")
        for k in ("notes","coils_without_any_valid_line_speed","coils_with_no_compatible_line","orders_without_compatible_coil","J_max","I_max","I_lt_maxphat_coils","Lmin_gt_L","Lmax_gt_L","vars_diff_vs_paper","binary_diff_vs_paper","solution_used_coils","tab_kpis","table6_kpis","kpi_diffs_vs_table6"):
            if k in r and r[k] not in ([], None): print("  ", k, ":", r[k])
