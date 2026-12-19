import sys, os
PK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PK)
import sp_model as sm, zen_sol as zs
BASE = os.environ.get("SP_DATASETS", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "datasets"))
for name in ["PS02","PS04","PS06","PS08","PS10","PS12","AS02","AS04","AS06","AS08"]:
    I = sm.load_instance(f"{BASE}/{name}/{name}.dat"); Z = zs.load_zenodo(f"{BASE}/{name}", name)
    co = Z["coils"].set_index("name"); a = Z["cl"][Z["cl"].assignLine > 0.5]
    n = bad_cc = bad_rw = bad_tot = 0; ex = None
    for r in a.itertuples():
        row = co.loc[r.coil]; ncc = round(row.nCrossCuts); rw = round(row.rolledUp)
        n += 1
        if abs(r.crossCutsTime - I.tbar * ncc) > 1e-6: bad_cc += 1; ex = ex or ("cc", r.coil, r.crossCutsTime, I.tbar * ncc)
        if abs(r.rewindingTime - I.tbar * rw) > 1e-6: bad_rw += 1; ex = ex or ("rw", r.coil, r.rewindingTime, I.tbar * rw)
        if abs(r.coilProccesTimeLine - (r.processingTime + r.crossCutsTime + r.rewindingTime)) > 1e-6: bad_tot += 1; ex = ex or ("tot", r.coil, r.coilProccesTimeLine, r.processingTime + r.crossCutsTime + r.rewindingTime)
    print(name, "assigned rows", n, "crossCutsTime != tbar*nCrossCuts:", bad_cc, "| rewindingTime != tbar*rolledUp:", bad_rw, "| total time mismatch:", bad_tot, ex or "")
