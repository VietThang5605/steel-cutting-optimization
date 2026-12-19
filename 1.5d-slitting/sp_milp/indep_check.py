"""Bộ kiểm tra khả thi ĐỘC LẬP cho bài toán Sierra-Paradinas và cs. (2024).

Không dùng biến, big-M hay ràng buộc của MILP (sp_model.build_model).  Chỉ dùng tham số dữ liệu (sp_model.load_instance
chỉ đọc file .dat) và một "nghiệm vật lý":

    sol[c] = dict(line=m|None, speed=s|None, x=độ dài cuộn được dùng (m), passes=số pass (= số lần cắt ngang + 1),
                  strips=[đơn hàng của từng dải đơn hàng], leftover=bề rộng dải thừa (mm, 0 nếu không có))

Từ đó tự suy ra bề rộng, khối lượng mỗi mảnh, số dao, thời gian, và kiểm từng luật.  Ký hiệu luật:
  R1 đơn-cuộn tương thích        R2 số dải (>=1 dải đơn hàng, <= J_c)     R3 cân bằng bề rộng (kể cả 2r edge trim khi cắt dọc)
  R4 dao và bề rộng tối thiểu    R5 line/tốc độ hợp lệ và chỉ gán line khi cuộn cần qua line
  R6 độ dài dùng (đủ hoặc một phần, cuộn đã xử lý không cuộn lại)         R7 số pass, độ dài mỗi pass
  R8 khối lượng mỗi mảnh dải ≤ b̄_o và khối lượng một pass ≤ b_m           R9 dải thừa: retail hợp lệ hoặc đủ nhỏ để là phế
  R10 khối lượng phục vụ mỗi đơn trong [b_o - u⁻, b_o + u⁺] (u⁻ chỉ bắt buộc với đơn bắt buộc)
Hàm mục tiêu Z = 10 f1 + f2 + 30 f3 được tính lại từ đầu (retail nếu đủ điều kiện, ngược lại phế).
"""
import os, sys, io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

S1, S2, S3, S4, S5 = 1.0, 4.0, 10.0, 1.0, 10.0
OM1, OM2, OM3 = 10.0, 1.0, 30.0


def check(I, sol, tol_w=0.05, tol_g=0.2, tol_l=1e-4):
    """Trả về (violations, info).  violations = [(luật, đối tượng, mô tả)]."""
    V = []
    bad = lambda rule, who, msg: V.append((rule, who, msg))
    slack = {}          # luật -> (số lần được kiểm, số lần chạm biên (độ dư <= 1e-3 tương đối), độ dư nhỏ nhất)
    def sl(rule, margin, scale=1.0):
        n, b, mn = slack.get(rule, (0, 0, float("inf")))
        slack[rule] = (n + 1, b + (1 if margin <= 1e-3 * max(scale, 1.0) else 0), min(mn, margin))
    served = {o: 0.0 for o in I.O}
    line_time = {m: 0.0 for m in I.M}
    f1 = 0.0
    n_retail = n_scrap = 0
    for c, s in sol.items():
        W, B, L, D = I.W[c], I.B[c], I.L[c], I.D[c]
        strips, y, x, i, m, sp = s["strips"], s["leftover"], s["x"], int(s["passes"]), s["line"], s["speed"]
        # ---- R1, R2
        for o in strips:
            if o not in I.Oc[c]:
                bad("R1", c, f"đơn {o} không tương thích với cuộn")
        if len(strips) < 1:
            bad("R2", c, "cuộn dùng nhưng không có dải đơn hàng")
        has_lo = y > tol_w
        n = len(strips) + (1 if has_lo else 0)
        if n > I.J[c]:
            bad("R2", c, f"{n} dải > J_c={I.J[c]}")
        slit = n >= 2
        # ---- R3 bề rộng
        tot = sum(I.wo[o] for o in strips) + (y if has_lo else 0.0) + (2 * I.r if slit else 0.0)
        if abs(tot - W) > tol_w:
            bad("R3", c, f"tổng bề rộng {tot:.3f} != W={W}")
        # ---- R6 độ dài
        full = abs(x - L) <= tol_l * L
        partial = not full
        if partial:
            sl("R6 độ dài một phần >= L_min", x - I.Lmin[c], L); sl("R6 độ dài một phần <= L_max", I.Lmax[c] - x, L)
            if x < I.Lmin[c] - tol_l * L or x > I.Lmax[c] + tol_l * L:
                bad("R6", c, f"độ dài dùng {x:.3f} ngoài [{I.Lmin[c]}, {I.Lmax[c]}]")
            if c in I.Cstar:
                bad("R6", c, "cuộn đã xử lý bị cuộn lại một phần")
        # ---- R7 pass
        if i < 1 or i > I.I[c]:
            bad("R7", c, f"số pass {i} ngoài [1, I_c={I.I[c]}]")
            i = max(1, min(i, I.I[c]))
        # ---- R5 line
        needs = slit or partial or i >= 2
        if needs != (m is not None):
            bad("R5", c, f"cần qua line={needs} nhưng line={m}")
        z = D * y * x / i if has_lo else 0.0      # khối lượng mỗi mảnh dải thừa
        if m is not None:
            opt = [o for o in I.opts[c] if o[0] == m and o[1] == sp]
            if not opt or m not in I.Mc[c]:
                bad("R5", c, f"line/tốc độ ({m},{sp}) không hợp lệ cho cuộn")
            else:
                _, _, k, wmin, tproc = opt[0]
                sl("R4 số dao", (k - 1) - n, 1)
                sl("R4 bề rộng tối thiểu (dải đơn)", min([I.wo[o] - wmin for o in strips] + [1e9]), wmin)
                if has_lo:
                    sl("R4 bề rộng tối thiểu (dải thừa)", y - wmin, wmin)
                sl("R7 số pass <= p_hat", I.phat[(c, m)] - i, 1)
                sl("R7 độ dài pass <= l_max", I.lbar[(c, m)] - x / i, I.lbar[(c, m)])
                sl("R7 độ dài pass >= l_min", x / i - I.llow[c], I.llow[c])
                sl("R8 khối lượng một pass <= b_m", I.bm[m] - (sum(D * I.wo[o] * x / i for o in strips) + z), I.bm[m])
                if n > k - 1:                                                   # R4 dao
                    bad("R4", c, f"{n} dải > k-1={k - 1} (dao tối đa {k})")
                for o in strips:                                                # R4 bề rộng tối thiểu
                    if I.wo[o] < wmin - tol_w:
                        bad("R4", c, f"dải đơn {o} rộng {I.wo[o]} < min cắt {wmin}")
                if has_lo and y < wmin - tol_w:
                    bad("R4", c, f"dải thừa {y:.2f} < min cắt {wmin}")
                if i > I.phat[(c, m)]:
                    bad("R7", c, f"{i} pass > p_hat={I.phat[(c, m)]}")
                xh = x / i
                if xh > I.lbar[(c, m)] + tol_l * L:
                    bad("R7", c, f"độ dài pass {xh:.2f} > l_max={I.lbar[(c, m)]}")
                if xh < I.llow[c] - tol_l * L:
                    bad("R7", c, f"độ dài pass {xh:.2f} < l_min={I.llow[c]}")
                wset = sum(D * I.wo[o] * x / i for o in strips) + z
                if wset > I.bm[m] + tol_g:                                      # R8 một pass
                    bad("R8", c, f"khối lượng một pass {wset:.1f} > b_m={I.bm[m]}")
                # thời gian: cắt + (số lần cắt ngang) * t_bar, cuộn một phần cần thêm một lần cắt để cuộn lại
                t = tproc + I.tbar * ((i - 1) + (1 if partial else 0))
                line_time[m] += t
        # ---- R8 mảnh theo khách hàng
        for o in strips:
            p = D * I.wo[o] * x / i
            sl("R8 mảnh dải đơn <= b̄_o", I.bobar[o] - p, I.bobar[o])
            if p > I.bobar[o] + tol_g:
                bad("R8", c, f"mảnh dải đơn {o}: {p:.1f} kg > b̄_o={I.bobar[o]}")
            served[o] += D * I.wo[o] * x
        # ---- R9 dải thừa; f1
        if has_lo:
            sl("R4 dải thừa <= W-2r-w_min", W - 2 * I.r - I.wlow[c] - y, W)
            tot_lo = D * y * x
            retail_ok = (y >= I.a - tol_w and z >= I.bmin - tol_g and y <= W - 2 * I.r - I.wlow[c] + tol_w)
            scrap_ok = y <= I.sbar[c] + tol_w
            if retail_ok:
                f1 += S1 * tot_lo; n_retail += 1
            elif scrap_ok:
                f1 += S2 * tot_lo; n_scrap += 1
            else:
                bad("R9", c, f"dải thừa y={y:.1f}, mảnh {z:.1f} kg: không đủ điều kiện retail và rộng hơn s̄={I.sbar[c]:.1f}")
                f1 += S2 * tot_lo
        f1 += S3 * (B - D * W * x)          # phần cuộn lại (rolled leftover)
    # ---- R10 dịch vụ khách hàng, f3
    f3 = 0.0
    for o in I.O:
        d = served[o] - I.bo[o]
        up, um = max(d, 0.0), max(-d, 0.0)
        sl("R10 vượt <= u⁺", I.uplus[o] - up, I.uplus[o])
        if o in I.Ostar:
            sl("R10 thiếu <= u⁻ (đơn bắt buộc)", I.uminus[o] - um, I.uminus[o])
        if up > I.uplus[o] + tol_g:
            bad("R10", o, f"vượt {up:.1f} kg > u⁺={I.uplus[o]:.1f}")
        if o in I.Ostar and um > I.uminus[o] + tol_g:
            bad("R10", o, f"thiếu {um:.1f} kg > u⁻={I.uminus[o]:.1f} (đơn bắt buộc)")
        f3 += up + (um if o in I.Ostar else 0.0)
    cmax = max(line_time.values()) if line_time else 0.0
    f2 = S4 * sum(line_time.values()) + S5 * cmax
    Z = OM1 * f1 + OM2 * f2 + OM3 * f3
    return V, dict(slack=slack, Z=Z, f1=f1, f2=f2, f3=f3, coils=len(sol), retail=n_retail, scrap=n_scrap,
                   T=sum(line_time.values()), Cmax=cmax, served=served)


# ---------------------------------------------------------------- bộ chuyển nghiệm -> "nghiệm vật lý"
def from_model(I, X, val):
    """Từ vector biến của sp_model (chỉ đọc kết quả, các biến nhị phân làm tròn)."""
    sol = {}
    for c in I.C:
        if val[X["alpha", c, 1]] < 0.5:
            continue
        strips = [o for j in range(1, I.J[c] + 1) for o in I.Oc[c] if val[X["mu", o, c, j]] > 0.5]
        line = speed = None
        for (m, s, k, w, t) in I.opts[c]:
            if val[X["rho", c, m, s]] > 0.5:
                line, speed = m, s
        npass = max(range(1, I.I[c] + 1), key=lambda i: val[X["delta", c, i]])
        sol[c] = dict(line=line, speed=speed, x=float(val[X["x", c]]), passes=npass, strips=strips,
                      leftover=float(val[X["y", c]]) if val[X["tau", c]] > 0.5 else 0.0)
    return sol


def from_zenodo(I, Z):
    """Từ 5 file .tab của Zenodo."""
    co = Z["coils"].set_index("name")
    asg = Z["cl"][Z["cl"].assignLine > 0.5]
    line_of = {r.coil: (r.line, r.speed) for r in asg.itertuples()}
    strips = {}
    for r in Z["ocs"][Z["ocs"].assignStrip > 0.5].itertuples():
        strips.setdefault(r.coil, []).append((int(r.strip), r.order))
    sol = {}
    for c in I.C:
        row = co.loc[c]
        if row.usedCoil < 0.5:
            continue
        passes = int(round(row.usedLength / row.passLength)) if row.passLength > 0 else 1
        m, s = line_of.get(c, (None, None))
        sol[c] = dict(line=m, speed=s, x=float(row.usedLength), passes=passes,
                      strips=[o for (_, o) in sorted(strips.get(c, []))],
                      leftover=float(row.unUsedWidth) if row.ifLeftsStrip > 0.5 else 0.0)
    return sol


if __name__ == "__main__":
    # python indep_check.py NAME [NAME...]  : kiểm tra nghiệm Zenodo của các instance bằng bộ kiểm tra độc lập
    import sp_model as sm, zen_sol as zs
    from check_instances import BASE, T6
    for name in sys.argv[1:]:
        I = sm.load_instance(f"{BASE}/{name}/{name}.dat")
        Z = zs.load_zenodo(f"{BASE}/{name}", name)
        sol = from_zenodo(I, Z)
        V, info = check(I, sol)
        print(f"{name}: {len(sol)} cuộn, vi phạm={len(V)}, Z_độc_lập={info['Z']:.2f} (bài {T6[name][5]})")
        for v in V[:8]:
            print("   ", v)
