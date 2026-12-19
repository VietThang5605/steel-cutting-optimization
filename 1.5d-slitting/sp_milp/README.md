# MILP xẻ cuộn thép (Sierra-Paradinas và cs., 2024) — dựng lại từ công thức trong bài

Bài không công bố code. Các file này dựng lại mô hình (1)–(68) từ công thức in trong bài và từ file `.dat` trên Zenodo (record 10123916).

## 1. Cài đặt (Mac, Gurobi 13 academic)
    pip install "gurobipy~=13.0" numpy pandas        # phải ~=13.0 cho khớp license Gurobi 13; bản 14 sẽ không nhận license
    export SP_DATASETS=$PWD/../datasets   # không đặt thì mặc định là thư mục ../datasets
Mỗi instance nằm trong folder riêng, ví dụ `$SP_DATASETS/PS04/PS04.dat` cùng 5 file nghiệm `.tab`.

## 2. Chạy các instance mà bài chứng minh tối ưu (Gurobi)
    D=$SP_DATASETS
    python run_gurobi.py $D/PS02/PS02.dat --zen $D/PS02 --sym --tl 3600 --out results     # bài: 1.218.442, 39 s
    python run_gurobi.py $D/PS04/PS04.dat --zen $D/PS04 --sym --tl 3600 --out results     # bài:   981.550, 21 s
    python run_gurobi.py $D/AS02/AS02.dat --zen $D/AS02 --sym --tl 3600 --out results     # bài: 1.866.610, 1331 s
- `--zen DIR`: bước 1 cố định các quyết định rời rạc theo nghiệm Zenodo rồi giải phần liên tục. Hàm mục tiêu phải bằng Z của bài (sai số < 1).
  Bước 2 giải tự do, ghi `NAME_sym.gurobi.log` / `.json` (trạng thái, thời gian, cận, gap, chỉ số kiểu Bảng 6).
- `--sym`: dùng ràng buộc phá đối xứng (68) (thứ tự đơn hàng = thứ tự trong `sOrders`; bài không nêu thứ tự này).
- `--threads 0` (mặc định) = Gurobi tự chọn. MacBook Air không có quạt nên chạy lâu sẽ bị giảm xung.
- Bài dùng Gurobi 10.0, 8 CPU, 32 GB; thời gian trên máy khác không so trực tiếp được.

## 3. Kiểm tra dữ liệu và mô hình (không cần Gurobi)
    pip install highspy scipy numpy pandas
    python check_instances.py                      # kiểm tra file .dat và .tab của cả 12 instance -> results/check_instances.json
    python check_fixed_solutions.py PS04 PS06 AS02 # cố định nghiệm Zenodo, giải LP, so Z với Bảng 6 (HiGHS)

## 3b. Kiểm tra độc lập (chiều "mô hình quá lỏng")
    python indep_check.py PS04 AS02                      # nghiệm Zenodo qua bộ kiểm tra độc lập (0 vi phạm, Z khớp)
    python stress_probe.py PS04 results --tl 45 --seeds 3   # giải với nhiều hàm mục tiêu thăm dò rồi kiểm từng nghiệm
    python diff_test.py PS04 --n 3000 --out results         # đột biến nghiệm Zenodo, so MILP với bộ kiểm tra (phải đồng ý 100%)
`indep_check.py` kiểm các luật vật lý (bề rộng, dao, độ dài, khối lượng, dải thừa, dịch vụ khách hàng) trực tiếp từ dữ liệu và tự tính lại Z, không dùng ràng buộc của MILP.
`run_gurobi.py` cũng đưa nghiệm cuối của Gurobi qua bộ kiểm tra này và ghi kết quả vào mục `indep_check` của file `.gurobi.json`.

## 4. Chạy bằng HiGHS (miễn phí, chậm hơn nhiều)
    python run_highs.py $D/PS04/PS04.dat PS04 out --tl 3600 --sym [--mipstart $D/PS04]

## Ghi chú về cách dựng
- Đơn vị: bề rộng mm, chiều dài m, khối lượng kg; D_c = mật độ × độ dày × 1000 (để D_c·W_c·L_c = B_c).
- Tốc độ (c,m,s) chỉ có hiệu lực khi số dao > 0 trong dữ liệu.
- J_c, I_c lấy từ `pMaximumNumberStrips`, `pMaximumNumberPassesCoil` (I_c trong dữ liệu thường khác max p̂_cm; hàng (37) chỉ có khi p̂_cm < I_c: PS08 330, PS12 6, AS06 1257, AS08 18, AS10 37, AS12 2, các instance còn lại 0. Trên cả 12 instance mọi hàng (37) đều là hệ quả của (40) cộng x ≤ L, vì L_c/i < l̲_c với mọi i > p̂_cm, nên (37) không làm đổi tập nghiệm nguyên; xem test37.py).
- q̂_cm (big-M của (42)) không có trong dữ liệu: dùng t̄·I_c + max t̂.
- s̄_c = max{a, b/(D_c·L̲_c)} (giá trị gợi ý trong bài).
- `pWeightOfCoil` (B_c) trong dữ liệu bị làm tròn: D_c·W_c·L_c lệch B_c tới ±0,26 kg ở mọi instance, trong khi mọi khối lượng trong mô hình là D_c·W_c·x_c.
  Big-M B_c của (38) (hệ số của λ_c và vế phải) vì vậy được lấy bằng max{B_c, D_c·W_c·L_c} (`I.Bw`). Với λ_c = 0 hàng này không giới hạn gì thêm, nên đây là big-M hợp lệ.
  Nếu dùng B_c thô thì một cuộn dùng nguyên, không qua line, một dải (vd. cuộn đã xử lý C49–C53 của AS02: D·W·L = 114,9431 > B = 114,94; file Zenodo ghi `usedWeight` = 114,9431) bị vô nghiệm 0,003 kg:
  7 trong 10 nghiệm Zenodo không khả thi, và Gurobi báo AS02 INFEASIBLE ngay trong presolve. Sau khi sửa, cả 10 nghiệm khả thi chặt (không nới gì) với Z như Bảng 6 (`strict_fixed.py`).
  Hàm `fixed_lp_gurobi` vẫn cho nới tối đa 0,3 trên c27/c38 làm lưới an toàn, nhưng không còn dùng tới.
