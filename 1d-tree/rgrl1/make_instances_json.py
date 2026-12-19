"""Gom 1000 instance cua repo heuristictree (data/execution/<nhom>/class_<k>.dat.tar.gz) thanh instances_all.json.
Cach dung:  python3 make_instances_json.py <thu muc data/execution> [instances_all.json]
Dinh dang trong tar: cac dong "L:1188", "n:9", "l: 51 355 ...", "d: 2 3 ..." """
import tarfile, json, sys, os
base = sys.argv[1]
dst = sys.argv[2] if len(sys.argv) > 2 else "instances_all.json"
out = {}
for g in range(1, 11):
    for k in range(1, 101):
        with tarfile.open(os.path.join(base, str(g), f"class_{k}.dat.tar.gz")) as tf:
            m = [m for m in tf.getmembers() if m.isfile() and m.name.endswith(".dat")][0]
            raw = tf.extractfile(m).read().decode()
        D = {}
        for line in raw.splitlines():
            if ":" in line:
                a, b = line.split(":", 1); D[a.strip()] = b.split()
        out[f"{g}_{k}"] = dict(L=int(D["L"][0]), l=[int(v) for v in D["l"]], d=[int(v) for v in D["d"]])
json.dump(out, open(dst, "w"))
print(len(out), "instance ->", dst)
