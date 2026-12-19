"""Tạo vi_du_sinh_mau.json cho hinh_kh_2: chạy quy tắc sinh mẫu tree15 (so_bo_sinh.py) trên cuộn C1 của PS06,
ba đơn O5, O4, O50, cắt hết chiều dài. Mẫu được chọn đọc từ ket_qua/bo_sinh/PS06_tree15_s1.sol.json.
Chạy: ~/.venvs/sp_milp/bin/python lay_vi_du_sinh_mau.py"""
import sys, json, collections
from pathlib import Path
DAY = Path(__file__).resolve().parent; KH = DAY.parents[1] / "1.5d-slitting" / "ket_hop"
sys.path.insert(0, str(KH))
from so_bo_sinh import *
n, cn, S = "PS06", "C1", ["O5", "O4", "O50"]
I = sm.load_instance(f"{B}/{n}/{n}.dat"); c = next(a for a in I.C if str(a) == cn); S = [next(o for o in I.O if str(o) == s) for s in S]
q = json.load(open(KH / "ket_qua/bo_sinh/PS06_tree15_s1.sol.json"))[cn]
x, w, cap = q["x"], [I.wo[o] for o in S], I.W[c] - 2 * I.r
assert abs(x - I.L[c]) < 1e-6
d = [int((I.bo[o] + I.uplus[o] + 1e-6) // (I.D[c] * I.wo[o] * x)) for o in S]
N = [k for (m, s, k, _, _) in I.opts[c] if (m, s) == (q["line"], q["speed"])][0] - 1
def lap(v, res, js):
    for j in js:
        y = min(int((res + 1e-9) // w[j]), d[j] - v[j], N - sum(v))
        if y > 0: v[j] += y; res -= y * w[j]
    return v
goc = lap([0] * 3, cap, range(3)); dong = [dict(x=goc, giu=None)]
for k in range(goc[0] - 1, -1, -1):
    dong.append(dict(x=lap([k, 0, 0], cap - k * w[0], range(1, 3)), giu=k))
P = tree15(cap, w, d, [N])
for r in dong:
    assert tuple(r["x"]) in P; r["du"] = cap - sum(a * b for a, b in zip(r["x"], w))
    r["hop_le"] = bool(bien_the(I, c, {o: a for o, a in zip(S, r["x"]) if a}, x))
dem = collections.Counter(q["strips"]); chon = [dem[str(o)] for o in S]
json.dump(dict(instance=n, cuon=cn, W=I.W[c], r=I.r, cap=cap, don=[str(o) for o in S], w=w, d=d, N=N, a=I.a, wmin=sorted({o[3] for o in I.opts[c]}), sbar=I.sbar[c], dong=dong, chon=chon, du_chon=q["leftover"],
               z_chon=I.D[c] * q["leftover"] * x / q["passes"], bmin=I.bmin, so_mau=len(P)), open(DAY / "vi_du_sinh_mau.json", "w"), ensure_ascii=False, indent=1)
print((DAY / "vi_du_sinh_mau.json").read_text())
