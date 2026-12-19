import json, sys, os, time, multiprocessing as mp
import numpy as np
sys.path.insert(0, os.getcwd())
import rgrl1
HERE = os.path.dirname(os.path.abspath(__file__))
INST = json.load(open(os.environ.get("RGRL1_INST", os.path.join(HERE, "instances_all.json"))))
VAR = {
 "A_1LP_ceil_ffdL":  dict(lp_rounds=1, round_mode="ceil",  finish="ffd_l"),
 "B_1LP_ceil_ffd":   dict(lp_rounds=1, round_mode="ceil",  finish="ffd"),
 "C_1LP_floor_ffd":  dict(lp_rounds=1, round_mode="floor", finish="ffd"),
 "D_1LP_floor_ffdL": dict(lp_rounds=1, round_mode="floor", finish="ffd_l"),
 "E_noLP_ffd":       dict(lp_rounds=0, round_mode="ceil",  finish="ffd"),
}
def job(args):
    key, v = args
    I = INST[key]
    t0 = time.time()
    out, ld, st = rgrl1.rgrl1(I["L"], I["l"], I["d"], rho=0.005, **VAR[v])
    ev = rgrl1.evaluate(I["L"], out, ld)
    ev.update(key=key, variant=v, time=time.time() - t0, npat=len(out))
    return ev
if __name__ == "__main__":
    keys = [f"{g}_{k}" for g in (1, 2, 3, 4) for k in range(1, 13)]
    jobs = [(k, v) for k in keys for v in VAR]
    done = set()
    if os.path.exists("variants.jsonl"):
        for line in open("variants.jsonl"):
            e = json.loads(line); done.add((e["key"], e["variant"]))
    jobs = [j for j in jobs if j not in done]
    print("jobs", len(jobs), flush=True)
    with mp.get_context("fork").Pool(2) as pool, open("variants.jsonl", "a") as f:
        for e in pool.imap_unordered(job, jobs):
            f.write(json.dumps(e) + "\n"); f.flush()
    print("finished", flush=True)
