"""Vẽ lại các hình số liệu của báo cáo (Hình 3.1, 3.2, 3.4, 5.2, 5.3) bằng matplotlib.

Chạy:  python3 ve_hinh_bao_cao.py
Kết quả ghi vào output/ cạnh file này. Các sơ đồ (Hình 1.1, 2.1, 3.3, 4.1, 4.2, 5.1) là file .tex
cùng thư mục, biên dịch bằng xelatex.
Đầu vào: 1d-tree/x_aux_impact/report_groups.json, 1d-tree/rgrl1/compare_paper_vs_ffd.csv,
1.5d-slitting/sp_milp/results_table6/*_sym_s1.gurobi.{log,json}, 1.5d-slitting/sp_milp/results_exp/*.log,
1.5d-slitting/sp_milp/results_gurobi/AS02_sym.gurobi.log.
"""
import csv, json, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import font_manager
for _f in ("regular", "bold", "italic", "bolditalic"):      # phông của TeX Live, để không rơi về phông khác
    for _p in Path("/usr/local/texlive").glob(f"20*/texmf-dist/fonts/opentype/public/tex-gyre/texgyretermes-{_f}.otf"):
        font_manager.fontManager.addfont(str(_p))

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]             # thư mục gốc kho mã
OUT = HERE / "output"; OUT.mkdir(exist_ok=True)
P1 = ROOT / "1d-tree"
P4 = ROOT / "1.5d-slitting" / "sp_milp"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["TeX Gyre Termes", "Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 10, "axes.labelsize": 10, "axes.titlesize": 10,
    "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
    "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "axes.titlelocation": "left", "savefig.bbox": "tight", "savefig.dpi": 400,
    "pdf.fonttype": 42,
})
FOCAL, ITEM_FC, ITEM_EC, GHOST = "#1F4E79", "#D6E2F0", "#3A4A5C", "#B0362A"
LH = r"$\hat{L}$"


# ---------------------------------------------------------------- bài 1: TREE có ghi vết
def tree_trace(L, l, d, fix=False):
    """Bản sao logic của tree.py (repo heuristictree), ghi lại mẫu của từng nhánh.
    fix=True đổi x_aux[...] = 1 thành += 1 ở hai chỗ (dòng 133 và 141 của tree.py)."""
    order = sorted(range(len(l)), key=lambda i: -l[i])
    l = [l[i] for i in order]; d = [d[i] for i in order]
    n = len(d); i = 0
    while i < n - 1:
        if l[i] == l[i + 1]:
            d[i] += d[i + 1]; l.pop(i + 1); d.pop(i + 1); n -= 1
        else:
            i += 1
    soma = sum(d); L_hat = L; bars = []
    while soma > 0:
        rec = {"l": list(l)}
        x_ini = [0] * n; small = l[-1]
        for i in range(n):
            x_ini[i] = min(L_hat // l[i], d[i]); L_hat -= x_ini[i] * l[i]
            if L_hat < small or L_hat == 0:
                break
        rec["soi"], rec["soi_Lhat"] = list(x_ini), L_hat
        cont = 1; L_aux = L; x_aux = [0] * n; x_aux[0] = x_ini[0]; x = x_ini; branches = []
        while L_aux != 0 and cont != n:
            x_fix = [0] * n
            x_fix[cont - 1] = x_aux[cont - 1] - 1 if x_aux[cont - 1] != 0 else 0
            L_aux = L - l[cont - 1] * x_fix[cont - 1]; x_aux = x_fix
            for j in range(cont, n):
                x_aux[j] = min(L_aux // l[j], d[j]); L_aux -= x_aux[j] * l[j]
                if L_aux > l[cont]:
                    if L_aux in l[0:cont]:
                        ra = l.index(L_aux)
                        x_aux[ra] = x_aux[ra] + 1 if fix else 1; L_aux = 0
                    else:
                        for ind in range(cont):
                            if 0 <= L_aux - l[ind] < L_hat:
                                L_aux -= l[ind]
                                x_aux[ind] = x_aux[ind] + 1 if fix else 1
                                break
            acc = L_aux < L_hat
            branches.append({"cont": cont, "x": list(x_aux), "L_aux": L_aux, "accepted": acc})
            if acc:
                L_hat = L_aux; x = x_aux
            cont += 1
        rec.update(branches=branches, chosen=list(x), L_hat=L_hat)
        bars.append(rec)
        d = [di - xi for di, xi in zip(d, x)]
        i = 0
        while i <= n - 1:
            if d[i] == 0:
                l.pop(i); d.pop(i); n -= 1
            else:
                i += 1
        n = len(d); soma -= sum(x); L_hat = L
    return bars


L = 1188
CLASS32 = ([51, 355, 236, 206, 226, 341, 215, 189, 431], [2, 3, 3, 2, 2, 2, 2, 1, 1])


def bar_segments(ax, y, lens, counts, minlab=45):
    x0 = 0
    for ln, c in zip(lens, counts):
        for _ in range(c):
            ax.add_patch(Rectangle((x0, y - 0.31), ln, 0.62, fc=ITEM_FC, ec=ITEM_EC, lw=0.6))
            if ln >= minlab:
                ax.text(x0 + ln / 2, y, str(ln), ha="center", va="center", fontsize=8)
            x0 += ln
    ax.add_patch(Rectangle((x0, y - 0.31), L - x0, 0.62, fc="white", ec="#6B6B6B", lw=0.6, hatch="////"))
    return x0


def hinh_3_1():
    rec = tree_trace(L, *CLASS32)[0]; lens = rec["l"]
    rows = [("Pha 1 (SOI)", rec["soi"], rec["soi_Lhat"], None)]
    rows += [(f"Nhánh {b['cont']}: giảm {lens[b['cont'] - 1]}", b["x"], b["L_aux"], b["accepted"]) for b in rec["branches"]]
    chosen = max(i for i, r in enumerate(rows) if r[3])
    fig, ax = plt.subplots(figsize=(5.0, 4.3)); n = len(rows); Lhat = rec["soi_Lhat"]
    for i, (lab, x, waste, acc) in enumerate(rows):
        y = n - 1 - i; bar_segments(ax, y, lens, x); foc = i == chosen
        ax.text(-25, y, lab, ha="right", va="center", fontsize=9, color=FOCAL if foc else "black",
                fontweight="bold" if foc else "normal")
        if i == 0 or acc:
            Lhat = waste; note = f"dư {waste}: {LH} = {waste}"
        else:
            note = f"dư {waste}: giữ {LH} = {Lhat}"
        ax.text(L + 25, y, note, ha="left", va="center", fontsize=9,
                color=FOCAL if foc else ("black" if (acc or i == 0) else "#6B6B6B"), fontweight="bold" if foc else "normal")
        if foc:
            ax.add_patch(Rectangle((-4, y - 0.42), L + 8, 0.84, fill=False, ec=FOCAL, lw=1.6))
    ax.axhline(n - 1.5, color="#9A9A9A", lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(-8, L + 8); ax.set_ylim(-0.7, n - 0.4); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 300, 600, 900, 1188]); ax.set_xlabel("Vị trí trên thanh (L = 1188)")
    ax.set_title("Mỗi nhánh thử một mẫu mới; nhánh 6 cho phần dư nhỏ nhất")
    fig.savefig(OUT / "hinh_3_1_tree_nhanh.pdf"); plt.close(fig)


def hinh_3_2():
    fig, axes = plt.subplots(2, 1, figsize=(4.8, 4.2), sharex=True, gridspec_kw={"height_ratios": [5, 4], "hspace": 0.38})
    for ax, fix, ttl in ((axes[0], False, "(a) Bản gốc (x_aux = 1): 5 thanh"), (axes[1], True, "(b) Bản sửa (x_aux += 1): 4 thanh")):
        recs = tree_trace(L, *CLASS32, fix=fix); n = len(recs)
        for b, r in enumerate(recs):
            y = n - 1 - b; x0 = bar_segments(ax, y, r["l"], r["chosen"], minlab=0); real = L - x0
            if not fix and r["L_hat"] != real:
                gx = x0
                for _ in range(2):
                    ax.add_patch(Rectangle((gx, y - 0.31), 236, 0.62, fc="white", alpha=0.88, ec="none", zorder=3))
                    ax.add_patch(Rectangle((gx, y - 0.31), 236, 0.62, fill=False, ec=GHOST, lw=1.1, ls=(0, (3, 1.5)), zorder=4))
                    ax.text(gx + 118, y, "236", ha="center", va="center", fontsize=8, color=GHOST, zorder=5); gx += 236
                note, col = f"code ghi {LH} = {r['L_hat']} (phế)\nthực tế dư {real} (leftover)", GHOST
            else:
                note, col = f"dư {real} ({'phế' if real < 51 else 'leftover'})", "black"
            ax.text(L + 25, y, note, ha="left", va="center", fontsize=9, color=col)
            ax.text(-25, y, f"Thanh {b + 1}", ha="right", va="center", fontsize=9)
        ax.set_xlim(-8, L + 8); ax.set_ylim(-0.6, n - 0.4); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_title(ttl)
    axes[1].set_xticks([0, 300, 600, 900, 1188]); axes[1].set_xlabel("Vị trí trên thanh (L = 1188)")
    fig.savefig(OUT / "hinh_3_2_class32_goc_va_sua.pdf"); plt.close(fig)


def hinh_3_4():
    rg = {r["group"]: r for r in json.load(open(P1 / "x_aux_impact" / "report_groups.json"))}
    cm = {int(r["g"]): r for r in csv.DictReader(open(P1 / "rgrl1" / "compare_paper_vs_ffd.csv"))}
    G = np.arange(1, 11)
    series = [("TREE (bài, Bảng 4)", [rg[g]["gap_paper"][0] for g in G], dict(marker="o", color=FOCAL), -0.18),
              ("TREE sửa x_aux (chạy lại)", [rg[g]["gap_fix"][0] for g in G], dict(marker="o", facecolor="white", edgecolor=FOCAL, lw=1.1), -0.06),
              ("RGR_L1 (bài, Bảng 5)", [float(cm[g]["gap_paper"]) for g in G], dict(marker="s", color="#C26A1B"), 0.06),
              ("FFD không LP (chạy lại)", [float(cm[g]["gap_ffd"]) for g in G], dict(marker="^", color="#6B6B6B"), 0.18)]
    fig, ax = plt.subplots(figsize=(5.6, 3.3))
    for g, c, d in zip(G, series[2][1], series[3][1]):
        ax.plot([g + 0.06, g + 0.18], [c, d], color="#C9C9C9", lw=1.0, zorder=1)
    for lab, ys, kw, off in series:
        ax.scatter(G + off, ys, s=30, zorder=3, label=lab, **kw)
    ax.set_xticks(G); ax.set_xlabel("Nhóm instance (100 instance mỗi nhóm)"); ax.set_ylabel("GAPbar (thanh so với cận dưới)")
    ax.set_ylim(-0.15, 6.2); ax.margins(x=0.04); ax.legend(loc="upper left", ncol=2, handletextpad=0.3, columnspacing=1.0)
    ax.set_title("RGR_L1 trong bài cao hơn FFD khoảng 1 thanh ở cả 10 nhóm")
    fig.savefig(OUT / "hinh_3_4_gapbar_theo_nhom.pdf"); plt.close(fig)


# ---------------------------------------------------------------- bài 2: log Gurobi
def parse_log(path):
    rows, on = [], False
    for line in open(path, errors="ignore"):
        if "Expl Unexpl" in line:
            on = True; continue
        if not on:
            continue
        if line.startswith(("Cutting planes", "Explored")):
            on = False; continue
        m = re.search(r"(\S+)\s+(\S+)\s+(\S+%|-)\s+\S+\s+(\d+)s\s*$", line)
        if m:
            def f(s):
                try: return float(s)
                except ValueError: return np.nan
            rows.append((int(m.group(4)), f(m.group(1)), f(m.group(2))))
    return np.array(rows, float)


def pct(v):
    s = f"{v:+.2g}" if abs(v) < 1 else f"{v:+.1f}"
    return (s + " %").replace(".", ",").replace("-", "−")


def hinh_5_2():
    paper = {"PS06": 1502368, "PS08": 1860073, "PS10": 1857757, "AS04": 685284, "AS06": 1192436, "AS08": 1346256}
    fig, axes = plt.subplots(2, 3, figsize=(6.3, 3.9), sharex=True, sharey=True, gridspec_kw={"wspace": 0.08, "hspace": 0.42})
    for ax, (N, Zp) in zip(axes.flat, paper.items()):
        arr = parse_log(P4 / "results_table6" / f"{N}_sym_s1.gurobi.log")
        js = json.load(open(P4 / "results_table6" / f"{N}_sym_s1.gurobi.json"))
        t = np.r_[arr[:, 0], js["runtime_s"]] / 60; inc = np.r_[arr[:, 1], js["obj"]]; bd = np.r_[arr[:, 2], js["bound"]]
        ok = ~np.isnan(inc)
        ax.axhline(0, color="#6B6B6B", lw=0.8, ls=(0, (4, 2)))
        ax.step(t, 100 * (bd / Zp - 1), where="post", color="#8C8C8C", lw=1.0)
        ax.step(t[ok], 100 * (inc[ok] / Zp - 1), where="post", color=FOCAL, lw=1.4)
        fin = 100 * (js["obj"] / Zp - 1)
        if fin < -3.5:
            ax.text(59, fin - 2.5, pct(fin), ha="right", va="top", fontsize=8, color=FOCAL)
        else:
            ax.text(59, max(fin, 0) + 2.5, pct(fin), ha="right", va="bottom", fontsize=8, color=FOCAL)
        ax.set_title(N); ax.set_ylim(-45, 15); ax.set_xlim(0, 61)
    for ax in axes[1]:
        ax.set_xticks([0, 20, 40, 60]); ax.set_xlabel("Thời gian (phút)")
    for ax in axes[:, 0]:
        ax.set_ylabel("So với Z của bài (%)")
    fig.legend([Line2D([], [], color=FOCAL, lw=1.4), Line2D([], [], color="#8C8C8C", lw=1.0),
                Line2D([], [], color="#6B6B6B", lw=0.8, ls=(0, (4, 2)))],
               ["nghiệm tốt nhất", "cận dưới", "Z của bài (Bảng 6)"], loc="lower center", bbox_to_anchor=(0.5, -0.07), ncol=3)
    fig.suptitle("Sau 3600 s, nghiệm tốt hơn Z của bài ở 5/6 instance (seed 1)", x=0.08, ha="left", fontsize=10, y=1.0)
    fig.savefig(OUT / "hinh_5_2_hoi_tu_bang6.pdf"); plt.close(fig)


def hinh_5_3():
    zopt = 1866609.76
    runs = [("Seed mặc định (0)", P4 / "results_gurobi" / "AS02_sym.gurobi.log", "#8C8C8C", (0, (4, 2)), (60, 0.3, "right")),
            ("Seed 1", P4 / "results_exp" / "AS02_sym_E2_seed1.gurobi.log", "#C26A1B", "-", (30.6, 0.0009, "left")),
            ("Seed 2", P4 / "results_exp" / "AS02_sym_E3_seed2.gurobi.log", FOCAL, "-", (11.8, 0.0009, "left"))]
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    for name, p, c, ls, (x, y, ha) in runs:
        txt = open(p, errors="ignore").read(); arr = parse_log(p)
        gf = float(re.findall(r"gap ([\d.]+)%", txt)[-1]); rt = float(re.findall(r"Explored \d+ nodes .* in ([\d.]+) seconds", txt)[-1])
        opt = "Optimal solution found" in txt
        ok = ~np.isnan(arr[:, 1]); g = np.clip(100 * (arr[ok, 1] - arr[ok, 2]) / arr[ok, 1], 1e-3, None)
        ax.step(np.r_[arr[ok, 0] / 60, rt / 60], np.r_[g, max(gf, 1e-3)], where="post", color=c, lw=1.3, ls=ls)
        hit = arr[np.isclose(arr[:, 1], zopt, rtol=0, atol=0.02)]
        if len(hit):
            ax.plot(hit[0, 0] / 60, 100 * (hit[0, 1] - hit[0, 2]) / hit[0, 1], "o", ms=5, color=c, mfc="white", mew=1.3)
        if opt:
            ax.plot(rt / 60, 1e-3, "*", ms=9, color=c)
        ax.text(x, y, f"{name}: {rt / 60:.0f} phút" if opt else f"{name}: hết 60 phút, gap 0,082 %",
                color=c if c != "#8C8C8C" else "#6B6B6B", fontsize=8, ha=ha, va="center" if opt else "bottom")
    ax.set_yscale("log"); ax.set_yticks([1e-3, 1e-2, 1e-1, 1, 10, 100]); ax.set_yticklabels(["0", "0,01", "0,1", "1", "10", "100"])
    ax.set_ylim(6e-4, 200); ax.set_xlim(0, 62); ax.set_xlabel("Thời gian (phút)"); ax.set_ylabel("Gap của Gurobi (%)")
    ax.set_title("AS02: cùng mô hình, thời gian chứng minh tối ưu phụ thuộc seed")
    fig.savefig(OUT / "hinh_5_3_as02_ba_seed.pdf"); plt.close(fig)


if __name__ == "__main__":      # chỉ vẽ một số hình: python3 ve_hinh_bao_cao.py hinh_3_4
    import sys
    for f in (hinh_3_1, hinh_3_2, hinh_3_4, hinh_5_2, hinh_5_3):
        if len(sys.argv) < 2 or f.__name__ in sys.argv[1:]:
            f(); print("xong", f.__name__)
