"""Vẽ các hình số liệu của phần kết hợp: hinh_kh_2, hinh_kh_3, hinh_kh_4.  Chạy: /usr/bin/python3 ve_hinh_ket_hop.py
Nguồn: vi_du_sinh_mau.json (lay_vi_du_sinh_mau.py), 1.5d-slitting/ket_hop/ket_qua/bo_sinh/*.json,
1.5d-slitting/ket_hop/ket_qua/khoi_dau_tree15/*_T3600_s1.{json,log}."""
import glob, collections, statistics as st
from ve_hinh_bao_cao import *
KQ = ROOT / "1.5d-slitting" / "ket_hop" / "ket_qua"
CAM, XAM = "#C26A1B", "#6B6B6B"
so = lambda v, k=1: f"{v:.{k}f}".replace(".", ",").replace("-", "−")


def hinh_kh_2():
    D = json.load(open(HERE / "vi_du_sinh_mau.json")); cap = D["cap"]; mau = ["#D6E2F0", "#A9C3DE", "#F3DCC3"]
    fig, ax = plt.subplots(figsize=(5.0, 2.75)); R = D["dong"]; n = len(R)
    for i, r in enumerate(R):
        y = n - 1 - i; x0 = 0; foc = r["x"] == D["chon"]; col = FOCAL if foc else "black" if r["hop_le"] else XAM; fw = "bold" if foc else "normal"
        for o, (k, w) in enumerate(zip(r["x"], D["w"])):
            for _ in range(k):
                ax.add_patch(Rectangle((x0, y - .31), w, .62, fc=mau[o], ec=ITEM_EC, lw=.6)); ax.text(x0 + w / 2, y, f"{w:.0f}", ha="center", va="center", fontsize=8); x0 += w
        ax.add_patch(Rectangle((x0, y - .31), cap - x0, .62, fc="white", ec=XAM, lw=.6, hatch="////"))
        ax.text(-20, y, "Pha 1: lấp tham lam" if r["giu"] is None else f"Giữ {r['giu']} dải 236, lấp lại", ha="right", va="center", fontsize=9, color=col, fontweight=fw)
        ax.text(cap + 20, y, f"dư {r['du']:.0f}" + (" (được chọn)" if foc else "" if r["hop_le"] else " (bị loại)"), ha="left", va="center", fontsize=9, color=col, fontweight=fw)
        if foc: ax.add_patch(Rectangle((-4, y - .42), cap + 8, .84, fill=False, ec=FOCAL, lw=1.6))
    ax.axhline(n - 1.5, color="#9A9A9A", lw=.6, ls=(0, (3, 2)))
    ax.set_xlim(-8, cap + 8); ax.set_ylim(-.6, n - .4); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 200, 400, 600, 800, cap]); ax.set_xlabel(f"Vị trí theo bề rộng cuộn sau khi trừ cắt mép (mm)")
    ax.legend([Rectangle((0, 0), 1, 1, fc=c, ec=ITEM_EC, lw=.6) for c in mau] + [Rectangle((0, 0), 1, 1, fc="white", ec=XAM, lw=.6, hatch="////")],
              [f"đơn {o} ({w:.0f} mm)" for o, w in zip(D["don"], D["w"])] + ["dải thừa"], loc="upper center", bbox_to_anchor=(.5, -.26), ncol=4, fontsize=8, handlelength=1.4, columnspacing=1.1)
    fig.savefig(OUT / "hinh_kh_2_sinh_mau.pdf"); plt.close(fig)


def hinh_kh_3():
    T = collections.defaultdict(list)
    for f in glob.glob(str(KQ / "bo_sinh" / "*_s*.json")):
        if f.endswith(".sol.json"): continue
        r = json.load(open(f)); T[r["instance"], r["gen"]].append(r["Z"])
    N = "PS02 PS04 PS06 PS08 PS10 PS12 AS02 AS04 AS06 AS08 AS10 AS12".split()
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 3.9), sharey=True, gridspec_kw={"wspace": .07, "width_ratios": [1, 1.15]})
    bo = [(axes[0], [("ffd_k", "ffd_k (1 seed)", "^", XAM, -.14), ("tree", "tree (1 seed)", "o", CAM, .14)], (-4, 45), "(a) Bỏ rẽ nhánh hoặc bỏ cải tiến"),
          (axes[1], [("rand", "rand (3 seed)", "s", XAM, -.14), ("all", "all (3 seed)", "D", CAM, .14)], (-4, 16), "(b) Ngẫu nhiên và liệt kê")]
    for ax, gs, lim, t in bo:
        ax.axvline(0, color=FOCAL, lw=1.3)
        for i in range(len(N)): ax.axhline(i, color="#E6E6E6", lw=.5, zorder=0)
        for g, lab, mk, c, off in gs:
            for i, n in enumerate(N):
                b = st.median(T[n, "tree15"]); z = [100 * (v / b - 1) for v in T[n, g]]; m = st.median(z)
                assert len(T[n, "tree15"]) == 3 and lim[0] <= m <= lim[1], (n, g, m)
                ax.plot([min(z), min(max(z), lim[1])], [i + off] * 2, color=c, lw=1.1)
                ax.plot(m, i + off, mk, color=c, ms=4.5, label=lab if i == 0 else None)
                if max(z) > lim[1]:
                    ax.plot(lim[1], i + off, ">", color=c, ms=4, clip_on=False); ax.text(lim[1] - .3, i + off + .42, f"tới +{so(max(z), 0)} %", ha="right", va="center", fontsize=7.5, color=c)
        ax.set_xlim(*lim); ax.set_title(t); ax.set_xlabel("Z so với trung vị tree15 (%)"); ax.legend(loc="upper center", bbox_to_anchor=(.5, -.15), ncol=2, handletextpad=.2)
    axes[0].set_yticks(range(len(N))); axes[0].set_yticklabels(N); axes[0].set_ylim(len(N) - .4, -.6)
    fig.savefig(OUT / "hinh_kh_3_bo_sinh.pdf"); plt.close(fig)


def hinh_kh_4():
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.9), sharex=True, gridspec_kw={"wspace": .2})
    for ax, n in zip(axes, ("AS10", "AS12")):
        for t, c in (("A", CAM), ("B_tree15", FOCAL)):
            p = KQ / "khoi_dau_tree15" / f"{n}_{t}_T3600_s1"; js = json.load(open(str(p) + ".json")); a = parse_log(str(p) + ".log")
            off = js.get("t_heuristic", 0); ts = np.r_[a[:, 0] + off, js["runtime"] + off] / 60
            inc = np.r_[a[:, 1], js["Z_kiem_tra"]] / 1e6; bd = np.r_[a[:, 2], js["bound"]] / 1e6
            if off: ts = np.r_[off / 60, ts]; inc = np.r_[js["Z_heuristic"] / 1e6, inc]; bd = np.r_[np.nan, bd]; ax.plot(off / 60, inc[0], "o", ms=5, mfc="white", mec=c, mew=1.3, zorder=5)
            ok = ~np.isnan(inc); ax.step(ts[ok], inc[ok], where="post", color=c, lw=1.5)
            ok = ~np.isnan(bd); ax.step(ts[ok], bd[ok], where="post", color=c, lw=1.0, ls=(0, (4, 2)))
        ax.set_ylim(.4, 2.4); ax.set_xlim(0, 61); ax.set_xticks([0, 15, 30, 45, 60]); ax.set_xlabel("Thời gian (phút)"); ax.set_title(n)
        ax.set_yticks([.5, 1, 1.5, 2]); ax.set_yticklabels(["0,5", "1,0", "1,5", "2,0"])
    axes[0].set_ylabel("Giá trị mục tiêu (triệu)")
    K = lambda c, **k: Line2D([], [], color=c, **k)
    fig.legend([K(CAM, lw=1.5), K(FOCAL, lw=1.5), K(FOCAL, marker="o", mfc="white", mew=1.3, ms=5, lw=0), K(XAM, lw=1, ls=(0, (4, 2)))],
               ["A: Gurobi tự chạy", "B: có điểm khởi đầu", "điểm khởi đầu của B", "cận dưới (cùng màu)"], loc="lower center", bbox_to_anchor=(.5, -.13), ncol=4, fontsize=8.5, columnspacing=1.2, handletextpad=.5)
    fig.savefig(OUT / "hinh_kh_4_ab_theo_thoi_gian.pdf"); plt.close(fig)


if __name__ == "__main__":
    for f in (hinh_kh_2, hinh_kh_3, hinh_kh_4): f(); print("xong", f.__name__)
