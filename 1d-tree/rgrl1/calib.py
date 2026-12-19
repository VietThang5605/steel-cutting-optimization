import json, sys, os, time, multiprocessing as mp
import numpy as np
sys.path.insert(0, os.getcwd())
import rgrl1
HERE = os.path.dirname(os.path.abspath(__file__))
INST = json.load(open(os.environ.get("RGRL1_INST", os.path.join(HERE, "instances_all.json"))))

def job(args):
    key, lp_cost, rho = args
    I = INST[key]
    t0 = time.time()
    out, ld, st = rgrl1.rgrl1(I["L"], I["l"], I["d"], rho=rho, lp_cost=lp_cost)
    ev = rgrl1.evaluate(I["L"], out, ld)
    ev.update(key=key, lp_cost=lp_cost, rho=rho, time=time.time() - t0, S=int(ld[0].min()), npat=len(out), **st)
    return ev

if __name__ == "__main__":
    cfgs = [("waste", 0.005), ("waste", 0.02), ("waste", 0.05), ("bars", 0.005), ("bars", 0.02)]
    keys = [f"{g}_{k}" for g in (1, 2, 3, 4) for k in range(1, 13)] + [f"{g}_{k}" for g in (5, 6) for k in range(1, 5)]
    jobs = [(k, c, r) for k in keys for (c, r) in cfgs]
    done = set()
    if os.path.exists("calib.jsonl"):
        for line in open("calib.jsonl"):
            e = json.loads(line); done.add((e["key"], e["lp_cost"], e["rho"]))
    jobs = [j for j in jobs if j not in done]
    print("jobs to do", len(jobs), flush=True)
    ctx = mp.get_context("fork")
    with ctx.Pool(2) as pool, open("calib.jsonl", "a") as f:
        for e in pool.imap_unordered(job, jobs):
            f.write(json.dumps(e) + "\n"); f.flush()
    print("finished", flush=True)
