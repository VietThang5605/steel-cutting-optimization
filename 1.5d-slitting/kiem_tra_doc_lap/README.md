# Kiểm tra chéo lần hai mô hình MILP (Sierra-Paradinas và cs., 2024)

Thư mục này lưu bản cài đặt riêng mô hình (1)–(68) viết trực tiếp từ công thức ở trang 4–7 của bài báo (không gọi `sp_model.build_model`, không đặt thêm cận trên suy diễn cho biến liên tục) để đối chiếu lần hai với `../sp_milp/sp_model.py`.

## Các file
- `clean_milp_verify.py`: mã dựng lại trực tiếp bằng `gurobipy` từ `ampl_dat.read_dat`, thực hiện 3 kiểm tra:
  1. Đối chiếu giá trị nới lỏng LP (LP relaxation) giữa bản cài đặt riêng và `sp_model.py` trên `PS02`, `PS04`, `PS06`, `PS08`, `AS02`.
  2. Giải tối ưu nguyên (`gap = 0`) trên `PS02` và `PS04` so với `sp_model.py` và Bảng 6.
  3. Kiểm tra tính nhất quán hai chiều giữa khoảng `[LB, Z]` của 6 kết quả 3.600 s (`results_table6/`) và Bảng 6.
- `run_20261216_gurobi13.log`: log chạy sạch bằng Gurobi 13.0.3 ngày 16/12/2026 (đã lọc bỏ các dòng license/email). Sai khác LP relaxation tương đối giữa hai bản cài $\le 5{,}0 \times 10^{-9}$ ở cả 5 instance; `PS02` và `PS04` đạt đúng giá trị tối ưu `1.218.442,0828` (2,38 s) và `981.550,2546` (2,65 s). Số biến và biến nhị phân trùng 5/5 với `sp_model.py`; số hàng ít hơn chủ yếu vì bản này bỏ các hàng thừa $\mu_{ocj} \le 1$ của (68) ở đơn cuối danh sách (VD: 16.078 hàng ở `PS02`), cộng thêm vài chục đến hơn trăm hàng khác biệt do cách viết (6), (15), (11), (32) thành hàng hay cận biến.

## Phạm vi kết luận
Phép kiểm chứng này là **đối chiếu lần hai bằng bản cài đặt riêng** (người viết đã xem cả PDF và `sp_model.py`), khẳng định `sp_model.py` và các cận biến bổ sung tương đương về đa diện LP và tập nghiệm nguyên với công thức (1)–(68) trên PDF (trừ big-M của (38) đã chỉnh có chủ đích), nhưng không chứng minh trùng tuyệt đối với mã AMPL không công bố của nhóm tác giả.
