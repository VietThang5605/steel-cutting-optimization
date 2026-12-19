"""Sinh các bảng số liệu của chương 5 (file .tex trong thư mục này) từ file kết quả.

Chạy: python3 make_tables.py --sizes sizes.json --t6 <thư mục results_table6>
- sizes.json: kích thước mô hình dựng lại (vars, binary, cons, coils, orders) của 12 instance,
  tạo bằng sp_model.build_model(I, symmetry=True).stats().
- results_table6: các file *_sym_s1.gurobi.json của lần chạy 3600 s.
Số liệu của bài (Bảng 6 của Sierra-Paradinas et al. 2024) gõ lại một lần ở PAPER bên dưới.
"""
import argparse, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Bảng 6 của bài: |O|, |C|, số ràng buộc, số biến, số biến 0-1, thời gian (s), Z, gap (%)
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
ORDER = ["PS02", "PS04", "PS06", "PS08", "PS10", "PS12", "AS02", "AS04", "AS06", "AS08", "AS10", "AS12"]


def n(x, d=0):
    """Số kiểu Việt Nam: dấu chấm ngăn nghìn, dấu phẩy thập phân."""
    s = f"{x:,.{d}f}"
    return s.replace(",", "X").replace(".", "{,}").replace("X", ".")


def bang_kich_thuoc(sizes):
    rows = []
    for N in ORDER:
        o, c, cons, var, b01, *_ = PAPER[N]
        s = sizes[N]
        rows.append(f"{N} & {s['orders']}{'$^*$' if s['orders'] != o else ''} & {n(c)} & {n(cons)} & {n(s['cons'])} & "
                    f"{n(var)} & {n(s['vars'])} & {n(b01)} & {n(s['binary'])} \\\\")
        assert s['vars'] == var - 3, N
        assert s['binary'] == b01 - 2 * c, N
        assert s['coils'] == c, N
    return "\n".join(rows)


def bang_3600(t6):
    rows = []
    for N in ["PS06", "PS08", "PS10", "AS04", "AS06", "AS08"]:
        js = json.load(open(Path(t6) / f"{N}_sym_s1.gurobi.json"))
        Zp, gp = PAPER[N][6], PAPER[N][7]
        d = 100 * (js["obj"] / Zp - 1)
        rows.append(f"{N} & {n(js['obj'], 0)} & {n(js['bound'], 0)} & {n(100 * js['gap'], 1)} & {n(Zp)} & {n(gp, 1)} & "
                    f"{'+' if d > 0 else '$-$'}{n(abs(d), 2)} \\\\")
        assert js["indep_check"]["violations"] == 0, N
    return "\n".join(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", required=True); ap.add_argument("--t6", required=True)
    a = ap.parse_args()
    (HERE / "bang_5_1_rows.tex").write_text(bang_kich_thuoc(json.load(open(a.sizes))) + "\n", encoding="utf-8")
    (HERE / "bang_5_4_rows.tex").write_text(bang_3600(a.t6) + "\n", encoding="utf-8")
    print("đã ghi bang_5_1_rows.tex, bang_5_4_rows.tex")
