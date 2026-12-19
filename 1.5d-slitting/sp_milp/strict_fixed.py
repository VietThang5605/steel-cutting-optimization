"""Strict check (NO slack anywhere): Zenodo discrete decisions fixed (x free), LP over the continuous variables.
usage: strict_fixed.py FLAG NAME...   FLAG = old (big-M B from data) | new (big-M D*W*L)"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sp_model as sm, zen_sol as zs
from check_instances import BASE
flag = sys.argv[1]
PAPER = {"PS02": 1218442, "PS04": 981550, "PS06": 1502368, "PS08": 1860073, "PS10": 1857757, "PS12": 2344593,
         "AS02": 1866610, "AS04": 685284, "AS06": 1192436, "AS08": 1346256}
for name in sys.argv[2:]:
    t0 = time.time()
    I = sm.load_instance(f"{BASE}/{name}/{name}.dat")
    m, X = sm.build_model(I, symmetry=bool(os.environ.get("SYM")), bigm_weight=(flag == "new"))
    Z = zs.load_zenodo(f"{BASE}/{name}", name)
    fix = zs.discrete_values(I, X, Z)
    h = sm.to_highs(m, relax_binaries_fixed=fix)
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.run()
    st = h.modelStatusToString(h.getModelStatus())
    z = h.getInfo().objective_function_value if st == "Optimal" else None
    print(json.dumps(dict(instance=name, bigM=flag, status=st, Z=None if z is None else round(z, 2), table6=PAPER.get(name),
                          wall_s=round(time.time() - t0, 1))), flush=True)
