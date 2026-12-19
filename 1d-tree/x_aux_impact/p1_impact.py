"""Paper 1 (Bressan et al. 2023): đo ảnh hưởng của lỗi gán x_aux[...] = 1 trong heuristictree/tree.py.
Chạy bản gốc (y hệt repo, chỉ thêm đo đạc, bỏ ghi output.txt) và bản sửa (+= 1) trên 1000 instance của repo.
usage: p1_impact.py REPO_DIR OUT_JSONL [groups...]"""
import sys, os, io, math, json, time, tarfile
from multiprocessing import Pool


def tree(L, l, d, fix=False, smallitem=0, qs=None):
    """Bản sao tree.py (commit f7d611d) dòng 59-180; khác: không ghi file, fix=True đổi hai chỗ '= 1' thành '+= 1',
    và ghi lại cho mỗi thanh: độ dài các chi tiết đã cắt, L_hat code ghi, có lần ghi đè làm mất chi tiết không."""
    n = len(d); leftover = 0; loss = 0; L_hat = L; bar = 1; x_ret = []
    qs(l, d, 0, n - 1)
    i = 0
    while i < (n - 1):
        if l[i] == l[i + 1]:
            d[i] += d[i + 1]; l.pop(i + 1); d.pop(i + 1); n -= 1
        else:
            i += 1
    n = len(d); soma = sum(d)
    small_ = smallitem
    if small_ == 0:
        small_ = l[-1]
    bars = []                     # (tổng độ dài đã cắt, L_hat ghi, pattern bị thiếu do ghi đè?)
    ow_events = 0                 # số lần ghi đè làm mất chi tiết (giá trị cũ >= 1), mọi nhánh
    while soma > 0:
        x_ini = [0] * n; x = [0] * n; x_aux = [0] * n; x_fix = [0] * n
        small = l[-1]
        for i in range(n):
            y = min(L_hat // l[i], d[i]); x_ini[i] = y; L_hat -= x_ini[i] * l[i]
            if (L_hat < small) or L_hat == 0:
                break
        cont = 1; L_aux = L; x_aux[0] = x_ini[0]; x = x_ini
        x_defect = False; cur_defect = False
        while (L_aux != 0) and (cont != n):
            x_fix = [0] * n; ra = -1
            if x_aux[cont - 1] != 0:
                x_fix[cont - 1] = x_aux[cont - 1] - 1
            else:
                x_fix[cont - 1] = 0
            L_fix = L - (l[cont - 1] * x_fix[cont - 1]); L_aux = L_fix; x_aux = x_fix
            cur_defect = False
            for j in range(cont, n):
                if l[j] != -1:
                    y = min(L_aux // l[j], d[j]); x_aux[j] = y; L_aux -= x_aux[j] * l[j]
                    if L_aux > l[cont]:
                        if L_aux in l[0:cont]:
                            ra = l.index(L_aux)
                            if x_aux[ra] >= 1 and not fix:
                                ow_events += 1; cur_defect = True
                            if fix: x_aux[ra] += 1
                            else:   x_aux[ra] = 1
                            L_aux = 0
                        else:
                            for ind in range(cont):
                                if ((L_aux - l[ind]) >= 0) and ((L_aux - l[ind]) < L_hat):
                                    L_aux -= l[ind]
                                    if x_aux[ind] >= 1 and not fix:
                                        ow_events += 1; cur_defect = True
                                    if fix: x_aux[ind] += 1
                                    else:   x_aux[ind] = 1
                                    break
            if L_aux < L_hat:
                L_hat = L_aux; x = x_aux; x_defect = cur_defect
            cont += 1
        x_ret.append(x)
        used = sum(xi * li for xi, li in zip(x, l))
        bars.append((used, L_hat, x_defect, [(li, xi) for li, xi in zip(l, x) if xi]))
        sum_x = sum(x)
        d = [di - xi for di, xi in zip(d, x)]
        i = 0
        while i <= (n - 1):
            if d[i] == 0:
                l.pop(i); d.pop(i); n -= 1
            else:
                i += 1
        n = len(d)
        if L_hat < small_:
            loss += L_hat; L_hat = L
        else:
            leftover += L_hat; L_hat = L
        soma -= sum_x; bar += 1
    return leftover, loss, bar, x_ret, bars, ow_events, small_

def read_instance(raw):
    D = {}
    for line in raw.decode().splitlines():
        if ":" in line:
            k, v = line.split(":", 1); D[k.strip()] = v.split()
    return int(D["L"][0]), [int(v) for v in D["l"]], [int(v) for v in D["d"]]

def run_one(args):
    repo, g, k = args
    sys.path.insert(0, repo)
    from heuristictree.quick_tree import quickSort as qs
    path = os.path.join(repo, "data", "execution", str(g), f"class_{k}.dat.tar.gz")
    with tarfile.open(path) as tf:
        mem = [m for m in tf.getmembers() if m.isfile() and m.name.endswith(".dat")]
        raw = tf.extractfile(mem[0]).read()
    L, l0, d0 = read_instance(raw)
    tot = sum(a * b for a, b in zip(l0, d0)); LB = math.ceil(tot / L); smin = min(l0)
    unusedLB = LB * L - tot
    res = dict(group=g, k=k, n=len(l0), L=L, LB=LB, B_left=unusedLB if unusedLB >= smin else 0, B_loss=unusedLB if unusedLB < smin else 0)
    for tag, fix in (("orig", False), ("fix", True)):
        t0 = time.time()
        left, loss, bar, x_ret, bars, ow, small_ = tree(L, list(l0), list(d0), fix=fix, qs=qs)
        el = time.time() - t0
        # kiểm độc lập: vừa thanh, đủ đúng nhu cầu
        dem = {}
        for a, b in zip(l0, d0): dem[a] = dem.get(a, 0) + b
        cut = {}
        ok = True
        tl = tlo = 0; nmis = 0; ndef = 0; waste_def = 0
        for used, lhat, dfc, pat in bars:
            if used > L: ok = False
            for li, xi in pat: cut[li] = cut.get(li, 0) + xi
            w = L - used
            if w < small_: tlo += w
            else: tl += w
            if w != lhat: nmis += 1; waste_def += w - lhat
            if dfc: ndef += 1
        if cut != dem: ok = False
        res[tag] = dict(bars=len(x_ret), bar_var=bar, left_rep=left, loss_rep=loss, left_true=tl, loss_true=tlo,
                        bars_misrecorded=nmis, extra_waste_unrecorded=waste_def, bars_defect_chosen=ndef,
                        overwrite_events=ow, valid=ok, time_s=round(el, 3))
    return res

if __name__ == "__main__":
    repo, out = sys.argv[1], sys.argv[2]
    groups = [int(x) for x in sys.argv[3:]] or list(range(1, 11))
    jobs = [(repo, g, k) for g in groups for k in range(1, 101)]
    jobs.sort(key=lambda t: -t[1])          # nhóm lớn trước để cân tải
    with Pool(2) as p, open(out, "a") as f:
        for r in p.imap_unordered(run_one, jobs):
            f.write(json.dumps(r) + "\n"); f.flush()
