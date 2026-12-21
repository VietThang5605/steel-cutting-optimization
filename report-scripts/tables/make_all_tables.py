"""Sinh toàn bộ các bảng số liệu (.tex) cho báo cáo từ các file kết quả thật.

Chạy từ thư mục gốc của kho mã:
    python3 report-scripts/tables/make_all_tables.py

Đầu ra nằm cạnh file này:
  Chương 2:
    - bang_2_1_tree_repro_rows.tex  : Tái hiện TREE gốc vs Bảng 2--4 của bài & phần dư thật
    - bang_2_2_tree_fix_rows.tex    : Tác động sửa lỗi x_aux trên 1.000 instance
    - bang_2_3_rgrl1_ffd_rows.tex   : RGR_L1 trong bài vs FFD thuần trên 1.000 instance
  Chương 5:
    - bang_5_1_rows.tex             : Kích thước mô hình (Bài vs Dựng lại)
    - bang_5_4_rows.tex             : Kết quả 3.600 s trên 6 instance (Bài vs Dựng lại)
    - bang_5_5_bosinh_cot_rows.tex  : Số cột sinh ra của 5 bộ sinh mẫu trên 12 instance
    - bang_5_6_bosinh_3seed_rows.tex: Chất lượng nghiệm Z của 5 bộ sinh (60 s, 3 seed)
    - bang_5_7_AB_300s_rows.tex     : Đối chứng A vs B ở 300 s (5 instance x 3 seed)
    - bang_5_8_AB_3600s_rows.tex    : Đối chứng A vs B ở 3.600 s (AS10, AS12)
"""
import collections
import csv
import glob
import json
import re
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

# Bảng 6 của Sierra-Paradinas và cs. (2024):
# |O|, |C|, số ràng buộc, số biến, số biến 0-1, thời gian (s), Z, gap (%)
PAPER = {
    "PS02": (25, 117, 43430, 11865, 5000, 39, 1218442, 0.0),
    "PS04": (25, 129, 44409, 13196, 5145, 21, 981550, 0.0),
    "PS06": (50, 175, 114551, 33310, 11373, 3600, 1502368, 10.8),
    "PS08": (50, 196, 225136, 73766, 14983, 3600, 1860073, 2.9),
    "PS10": (75, 223, 353968, 96182, 22060, 3600, 1857757, 28.8),
    "PS12": (75, 222, 140138, 38918, 12644, 3600, 2344594, 0.0),
    "AS02": (25, 935, 524571, 125193, 48415, 1331, 1866610, 0.0),
    "AS04": (25, 798, 431955, 119272, 45749, 3600, 685284, 19.3),
    "AS06": (50, 1136, 1110335, 329016, 82446, 3600, 1192436, 39.6),
    "AS08": (50, 1579, 886493, 224212, 81118, 3600, 1346256, 5.3),
    "AS10": (75, 1690, 1243676, 326788, 98853, 3600, None, None),
    "AS12": (75, 1783, 1549540, 383708, 114482, 3600, None, None),
}
ORDER = ["PS02", "PS04", "PS06", "PS08", "PS10", "PS12",
         "AS02", "AS04", "AS06", "AS08", "AS10", "AS12"]


def vn(x, d=0):
    """Định dạng số kiểu Việt Nam: dấu chấm hàng nghìn, dấu phẩy thập phân."""
    s = f"{x:,.{d}f}"
    return s.replace(",", "X").replace(".", ",").replace("X", ".")


def vn_math(x, d=0):
    """Định dạng số kiểu Việt Nam dùng được trong chế độ toán (dùng {,} tránh khoảng trắng sau dấu phẩy)."""
    s = f"{x:,.{d}f}"
    return s.replace(",", "X").replace(".", "{,}").replace("X", ".")


def vn_signed(x, d=1):
    sign = "+" if x > 0 else ("$-$" if x < 0 else "")
    return f"{sign}{vn_math(abs(x), d)}"


# ------------------------------------------------------------------ Chương 2
def gen_ch2_tables():
    rg_path = ROOT / "1d-tree" / "x_aux_impact" / "report_groups.json"
    groups = json.loads(rg_path.read_text(encoding="utf-8"))

    # Kiểm tra bảo toàn vật liệu đối chiếu ffd_all.csv
    ffd_all_path = ROOT / "1d-tree" / "rgrl1" / "ffd_all.csv"
    demand_sum_by_g = collections.defaultdict(list)
    with ffd_all_path.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            # bars * 1188 - loss - leftover = sum(l*d)
            g = int(row["g"])
            tot = int(row["bars"]) * 1188 - int(row["loss"]) - int(row["leftover"])
            demand_sum_by_g[g].append(tot)

    # Bảng 2.1: Tái hiện TREE gốc so với Bảng 2-4 của bài & sai số bảo toàn vật liệu
    rows_2_1 = []
    for rec in groups:
        g = rec["group"]
        p_bar, p_left, p_loss = rec["paper"]
        o_bar, o_left, o_loss = rec["orig"]
        t_left, t_loss = rec["orig_true"]
        assert abs(p_bar - o_bar) < 1e-9 and abs(p_left - o_left) < 1e-9 and abs(p_loss - o_loss) < 1e-9
        # Chênh lệch giữa phần thừa thật và phần thừa báo cáo
        diff_xaux = (t_left + t_loss) - (o_left + o_loss)
        # Kiểm tra khớp tuyệt đối với thiếu hụt bảo toàn vật liệu
        mean_dem = sum(demand_sum_by_g[g]) / len(demand_sum_by_g[g])
        mat_err = (o_bar * 1188 - (o_left + o_loss)) - mean_dem
        assert abs(mat_err - diff_xaux) < 1e-2, (g, mat_err, diff_xaux)
        rows_2_1.append(
            f"{g} & {vn(o_bar, 2)} & {vn(o_left, 2)} & {vn(t_left, 2)} & "
            f"{vn(o_loss, 2)} & {vn(t_loss, 2)} & {vn(diff_xaux, 2)} \\\\"
        )
    (HERE / "bang_2_1_tree_repro_rows.tex").write_text("\n".join(rows_2_1) + "\n", encoding="utf-8")

    # Bảng 2.2: Ảnh hưởng bản sửa x_aux (+= 1) trên 1.000 instance
    rows_2_2 = []
    tot_mis = tot_bdef = tot_dec = tot_inc = tot_lb0 = tot_lb1 = tot_bdiff = 0
    for rec in groups:
        g = rec["group"]
        tot_mis += rec["inst_chosen"]
        tot_bdef += rec["bars_defect"]
        tot_dec += rec["dec"]
        tot_inc += rec["inc"]
        tot_lb0 += rec["lb_orig"]
        tot_lb1 += rec["lb_fix"]
        tot_bdiff += rec["bars_diff_sum"]
        rows_2_2.append(
            f"{g} & {rec['inst_chosen']} & {rec['bars_defect']} & "
            f"{vn(rec['orig'][0], 2)} & {vn(rec['fix'][0], 2)} & "
            f"{rec['dec']}/{rec['inc']} & {vn_signed(rec['bars_diff_sum'], 0)} & "
            f"{rec['lb_orig']} $\\rightarrow$ {rec['lb_fix']} & "
            f"{vn(rec['gap_orig'][0], 2)} $\\rightarrow$ {vn(rec['gap_fix'][0], 2)} \\\\"
        )
    rows_2_2.append("\\midrule")
    rows_2_2.append(
        f"\\textbf{{Tổng}} & \\textbf{{{tot_mis}}} & \\textbf{{{tot_bdef}}} & "
        f"-- & -- & \\textbf{{{tot_dec}/{tot_inc}}} & \\textbf{{{vn_signed(tot_bdiff, 0)}}} & "
        f"\\textbf{{{tot_lb0} $\\rightarrow$ {tot_lb1}}} & -- \\\\"
    )
    (HERE / "bang_2_2_tree_fix_rows.tex").write_text("\n".join(rows_2_2) + "\n", encoding="utf-8")

    # Bảng 2.3: RGR_L1 trong bài vs FFD thuần trên 1.000 instance
    cmp_path = ROOT / "1d-tree" / "rgrl1" / "compare_paper_vs_ffd.csv"
    rows_2_3 = []
    with cmp_path.open(encoding="utf-8") as f:
        for r in csv.DictReader(f):
            g = int(r["g"])
            rows_2_3.append(
                f"{g} & {vn(float(r['bar_paper']), 2)} & {vn(float(r['bar_ffd']), 2)} & "
                f"+{vn(float(r['dbar']), 2)} & {vn(float(r['gap_paper']), 2)} & "
                f"{vn(float(r['gap_ffd']), 2)} & {vn(float(r['loss_paper']), 1)} & "
                f"{vn(float(r['loss_ffd']), 1)} & {vn(float(r['left_paper']), 1)} & "
                f"{vn(float(r['left_ffd']), 1)} \\\\"
            )
    (HERE / "bang_2_3_rgrl1_ffd_rows.tex").write_text("\n".join(rows_2_3) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ Chương 5 (MILP gốc)
def gen_ch5_milp_tables():
    sizes = json.loads((HERE / "sizes.json").read_text(encoding="utf-8"))
    t6_dir = ROOT / "1.5d-slitting" / "sp_milp" / "results_table6"

    rows_5_1 = []
    for N in ORDER:
        o, c, cons, var, b01, *_ = PAPER[N]
        s = sizes[N]
        assert s["vars"] == var - 3, N
        assert s["binary"] == b01 - 2 * c, N
        assert s["coils"] == c, N
        rows_5_1.append(
            f"{N} & {s['orders']}{'$^*$' if s['orders'] != o else ''} & {vn(c)} & "
            f"{vn(cons)} & {vn(s['cons'])} & {vn(var)} & {vn(s['vars'])} & "
            f"{vn(b01)} & {vn(s['binary'])} \\\\"
        )
    (HERE / "bang_5_1_rows.tex").write_text("\n".join(rows_5_1) + "\n", encoding="utf-8")

    rows_5_4 = []
    for N in ["PS06", "PS08", "PS10", "AS04", "AS06", "AS08"]:
        js = json.loads((t6_dir / f"{N}_sym_s1.gurobi.json").read_text(encoding="utf-8"))
        assert js["indep_check"]["violations"] == 0, N
        Zp, gp = PAPER[N][6], PAPER[N][7]
        d = 100.0 * (js["obj"] / Zp - 1.0)
        rows_5_4.append(
            f"{N} & {vn(js['obj'], 0)} & {vn(js['bound'], 0)} & {vn(100 * js['gap'], 1)} & "
            f"{vn(Zp)} & {vn(gp, 1)} & {vn_signed(d, 2)} \\\\"
        )
    (HERE / "bang_5_4_rows.tex").write_text("\n".join(rows_5_4) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ Chương 5 (Matheuristic)
def gen_ch5_matheuristic_tables():
    bs_dir = ROOT / "1.5d-slitting" / "ket_hop" / "ket_qua" / "bo_sinh"
    G = ["ffd_k", "rand", "tree", "tree15", "all"]
    data = collections.defaultdict(list)
    for p in sorted(bs_dir.glob("*_s*.json")):
        if p.name.endswith(".sol.json"):
            continue
        r = json.loads(p.read_text(encoding="utf-8"))
        assert r.get("vi_pham", 0) == 0, p
        data[(r["instance"], r["gen"])].append(r)

    # Bảng 5.5: Số cột sinh ra (seed 1) của 5 bộ sinh trên 12 instance
    rows_5_5 = []
    tot_cols = collections.Counter()
    for N in ORDER:
        vals = []
        for g in G:
            r1 = [r for r in data[(N, g)] if r["seed"] == 1][0]
            vals.append(r1["columns"])
            tot_cols[g] += r1["columns"]
        ratio = vals[4] / vals[3]  # all / tree15
        rows_5_5.append(
            f"{N} & " + " & ".join(vn(v) for v in vals) + f" & {vn(ratio, 2)}$\\times$ \\\\"
        )
    rows_5_5.append("\\midrule")
    tot_ratio = tot_cols["all"] / tot_cols["tree15"]
    rows_5_5.append(
        "\\textbf{Tổng} & " + " & ".join(f"\\textbf{{{vn(tot_cols[g])}}}" for g in G) +
        f" & \\textbf{{{vn(tot_ratio, 2)}$\\times$}} \\\\"
    )
    (HERE / "bang_5_5_bosinh_cot_rows.tex").write_text("\n".join(rows_5_5) + "\n", encoding="utf-8")

    # Bảng 5.6: Chất lượng nghiệm Z của 5 bộ sinh (60 s, 8 luồng; trung vị & min-max cho 3 seed)
    rows_5_6 = []
    for N in ORDER:
        cells = []
        z_t15_med = st.median([r["Z"] for r in data[(N, "tree15")]])
        for g in G:
            zs = [r["Z"] for r in data[(N, g)] if r["Z"] is not None]
            if len(zs) == 1:
                cells.append(vn(zs[0], 0))
            else:
                med, lo, hi = st.median(zs), min(zs), max(zs)
                # Định dạng gọn 2 dòng nhỏ trong ô hoặc trung vị + (±dải)
                if hi - lo < 1.0:
                    cells.append(vn(med, 0))
                else:
                    spread_pct = 100.0 * (hi - lo) / med
                    cells.append(f"{vn(med, 0)} \\scriptsize({vn(spread_pct, 1)}\\%)")
        Zp = PAPER[N][6]
        if Zp is None:
            ref_str = "--"
            diff_str = "--"
        else:
            ref_str = vn(Zp, 0)
            diff_str = vn_signed(100.0 * (z_t15_med / Zp - 1.0), 2)
        rows_5_6.append(f"{N} & " + " & ".join(cells) + f" & {ref_str} & {diff_str} \\\\")
    (HERE / "bang_5_6_bosinh_3seed_rows.tex").write_text("\n".join(rows_5_6) + "\n", encoding="utf-8")

    # Bảng 5.7: Đối chứng A vs B ở mốc 300 s (5 instance x 3 seed)
    kd_dir = ROOT / "1.5d-slitting" / "ket_hop" / "ket_qua" / "khoi_dau_tree15"
    R300 = {}
    R3600 = {}
    for p in sorted(kd_dir.glob("*.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        assert d["vi_pham"] == 0 and d.get("vi_pham_heuristic", 0) == 0, p
        if int(d["tong"]) == 300:
            R300[(d["instance"], d["cach"], d["seed"])] = d
        elif int(d["tong"]) == 3600:
            R3600[(d["instance"], d["cach"], d["seed"])] = d

    rows_5_7 = []
    insts_ab = ["PS10", "AS06", "AS08", "AS10", "AS12"]
    for idx, N in enumerate(insts_ab):
        for s in (1, 2, 3):
            a = R300[(N, "A", s)]
            b = R300[(N, "B", s)]
            za, zb = a["Z_kiem_tra"], b["Z_kiem_tra"]
            ga = 100.0 * (1.0 - a["bound"] / za)
            gb = 100.0 * (1.0 - b["bound"] / zb)
            diff = 100.0 * (zb / za - 1.0)
            # Đánh dấu * nếu Z_model != Z_kiem_tra (vụ theta=0 ở AS06 s3, AS12 s1)
            a_mark = "$^*$" if abs(a["Z"] - za) > 1.0 else ""
            inst_col = N if s == 1 else ""
            rows_5_7.append(
                f"{inst_col} & {s} & {vn(za, 0)}{a_mark} & {vn(a['bound'], 0)} & {vn(ga, 1)} & "
                f"{vn(b['Z_heuristic'], 0)} & {vn(zb, 0)} & {vn(b['bound'], 0)} & {vn(gb, 1)} & "
                f"{vn_signed(diff, 1)} \\\\"
            )
        if idx < len(insts_ab) - 1:
            rows_5_7.append("\\midrule")
    (HERE / "bang_5_7_AB_300s_rows.tex").write_text("\n".join(rows_5_7) + "\n", encoding="utf-8")

    # Bảng 5.7b: Đối chứng A vs B ở 300 s trên 7 instance còn lại (chạy 21/12, chay_AB_bay_bai.sh)
    rows_5_7b = []
    insts_ab7 = ["PS02", "PS04", "PS06", "PS08", "PS12", "AS02", "AS04"]
    for idx, N in enumerate(insts_ab7):
        for s in (1, 2, 3):
            a = R300[(N, "A", s)]
            b = R300[(N, "B", s)]
            za, zb = a["Z_kiem_tra"], b["Z_kiem_tra"]
            ga = 100.0 * max(0.0, 1.0 - a["bound"] / za)
            gb = 100.0 * max(0.0, 1.0 - b["bound"] / zb)
            diff = 100.0 * (zb / za - 1.0)
            if abs(diff) < 0.005:
                diff = 0.0
            a_mark = "$^\\dagger$" if abs(a["Z"] - za) > 1.0 else ""
            inst_col = N if s == 1 else ""
            rows_5_7b.append(
                f"{inst_col} & {s} & {vn(za, 0)}{a_mark} & {vn(a['bound'], 0)} & {vn(ga, 2)} & "
                f"{vn(b['Z_heuristic'], 0)} ({vn(b['t_heuristic'], 1)}) & {vn(zb, 0)} & {vn(b['bound'], 0)} & {vn(gb, 2)} & "
                f"{vn_signed(diff, 2)} \\\\"
            )
        if idx < len(insts_ab7) - 1:
            rows_5_7b.append("\\midrule")
    (HERE / "bang_5_7b_AB_300s_bay_bai_rows.tex").write_text("\n".join(rows_5_7b) + "\n", encoding="utf-8")

    # Bảng 5.8: Đối chứng A vs B ở mốc 3.600 s (AS10, AS12, seed 1)
    rows_5_8 = []
    for N in ("AS10", "AS12"):
        a = R3600[(N, "A", 1)]
        b = R3600[(N, "B", 1)]
        za, zb = a["Z_kiem_tra"], b["Z_kiem_tra"]
        ga = 100.0 * (1.0 - a["bound"] / za)
        gb = 100.0 * (1.0 - b["bound"] / zb)
        diff = 100.0 * (zb / za - 1.0)
        rows_5_8.append(
            f"{N} & A (MILP thuần) & -- & {vn(za, 0)} & {vn(a['bound'], 0)} & {vn(ga, 1)} & -- \\\\"
        )
        rows_5_8.append(
            f" & B (\\code{{tree15}} + MILP) & {vn(b['Z_heuristic'], 0)} ({vn(b['t_heuristic'], 1)} s) & "
            f"{vn(zb, 0)} & {vn(b['bound'], 0)} & {vn(gb, 1)} & {vn_signed(diff, 2)} \\\\"
        )
        if N == "AS10":
            rows_5_8.append("\\midrule")
    (HERE / "bang_5_8_AB_3600s_rows.tex").write_text("\n".join(rows_5_8) + "\n", encoding="utf-8")


if __name__ == "__main__":
    gen_ch2_tables()
    gen_ch5_milp_tables()
    gen_ch5_matheuristic_tables()
    n = len(list(HERE.glob("*_rows.tex")))
    print(f"Đã sinh {n} file bảng .tex trong report-scripts/tables/")
