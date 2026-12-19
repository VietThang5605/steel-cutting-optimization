"""Build the Sierra-Paradinas MILP for one instance and solve it with HiGHS.
usage: run_highs.py DAT NAME OUTDIR [--sym] [--tl SEC] [--threads N] [--gap G] [--mipstart ZENDIR]"""
import argparse, json, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sp_model as sm, zen_sol as zs
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("dat"); ap.add_argument("name"); ap.add_argument("out")
ap.add_argument("--sym", action="store_true"); ap.add_argument("--tl", type=float, default=3600)
ap.add_argument("--threads", type=int, default=1); ap.add_argument("--gap", type=float, default=1e-4)
ap.add_argument("--mipstart", default=None)
ap.add_argument("--tag", default="")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
tag = a.name + ("_sym" if a.sym else "_nosym") + a.tag
t0 = time.time()
I = sm.load_instance(a.dat)
m, X = sm.build_model(I, symmetry=a.sym)
st = m.stats()
print(tag, "model", st, "build %.1fs" % (time.time() - t0), flush=True)
h = sm.to_highs(m)
h.setOptionValue("time_limit", a.tl)
h.setOptionValue("threads", a.threads)
h.setOptionValue("mip_rel_gap", a.gap)
h.setOptionValue("log_file", f"{a.out}/{tag}.highs.log")
h.setOptionValue("output_flag", True)
h.setOptionValue("log_to_console", False)
h.setOptionValue("random_seed", 0)
if a.mipstart:
    Z = zs.load_zenodo(a.mipstart, a.name)
    fix = zs.discrete_values(I, X, Z)
    # complete start: solve the LP with fixed discrete decisions first to get continuous values
    h2 = sm.to_highs(m, relax_binaries_fixed=fix); h2.setOptionValue("output_flag", False); h2.run()
    sol = h2.getSolution()
    import highspy
    s0 = highspy.HighsSolution(); s0.col_value = list(sol.col_value)
    h.setSolution(s0)
t1 = time.time()
h.run()
el = time.time() - t1
info = h.getInfo()
res = dict(tag=tag, instance=a.name, symmetry=a.sym, threads=a.threads, time_limit=a.tl, wall_s=el,
           status=h.modelStatusToString(h.getModelStatus()), obj=info.objective_function_value,
           bound=info.mip_dual_bound, gap=info.mip_gap, nodes=info.mip_node_count, model=st,
           highs="1.16.0", mipstart=bool(a.mipstart))
sol = h.getSolution()
if info.primal_solution_status == 2:
    vals = list(sol.col_value)
    np.save(f"{a.out}/{tag}.sol.npy", np.array(vals))
json.dump(res, open(f"{a.out}/{tag}.result.json", "w"), indent=1)
print(json.dumps(res, indent=1), flush=True)
