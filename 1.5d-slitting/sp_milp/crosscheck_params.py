"""So tham số mô hình (đọc từ .dat) với các cột tham số theo (cuộn, line, tốc độ) trong file nghiệm Zenodo
(<N>_coils_lines_results.tab, do chính mô hình AMPL của tác giả xuất ra)."""
import sys, os, math
PK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PK)
import sp_model as sm, zen_sol as zs
BASE = os.environ.get("SP_DATASETS", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "datasets"))
cols = ["maxNumberKnives", "minCuttingWidth", "maxLengthSetStrips", "maxWeightSetStrips", "processingTime", "crossCutsTime"]
tot = {k: [0, 0] for k in cols}
for name in ["PS02","PS04","PS06","PS08","PS10","PS12","AS02","AS04","AS06","AS08","AS10","AS12"]:
    I = sm.load_instance(f"{BASE}/{name}/{name}.dat")
    Z = zs.load_zenodo(f"{BASE}/{name}", name)
    cl = Z["cl"]
    opts = {(c, m, s): (k, w, t) for c in I.C for (m, s, k, w, t) in I.opts[c]}
    bad = {k: 0 for k in cols}; n = 0; ex = {}
    for r in cl.itertuples():
        key = (r.coil, r.line, r.speed)
        if r.maxNumberKnives <= 0:          # opción no disponible
            if key in opts: bad["maxNumberKnives"] += 1; ex.setdefault("maxNumberKnives", key)
            continue
        if key not in opts:
            bad["maxNumberKnives"] += 1; ex.setdefault("missing", key); continue
        n += 1
        k, w, t = opts[key]
        chk = {"maxNumberKnives": (r.maxNumberKnives, k), "minCuttingWidth": (r.minCuttingWidth, w),
               "maxLengthSetStrips": (r.maxLengthSetStrips, I.lbar.get((r.coil, r.line))),
               "maxWeightSetStrips": (r.maxWeightSetStrips, I.bm.get(r.line)),
               "processingTime": (r.processingTime, t), "crossCutsTime": (r.crossCutsTime, I.tbar)}
        for cname, (a, b) in chk.items():
            tot[cname][0] += 1
            if b is None or abs(a - b) > 1e-6 * max(1.0, abs(a)):
                bad[cname] += 1; tot[cname][1] += 1; ex.setdefault(cname, (key, a, b))
    print(name, "rows compared", n, "mismatches", {k: v for k, v in bad.items() if v}, "examples", ex if ex else "")
print("TOTAL (compared, mismatched):", {k: tuple(v) for k, v in tot.items()})
