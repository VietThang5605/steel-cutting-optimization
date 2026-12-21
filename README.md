# Nghiên cứu xây dựng mô hình tối ưu hóa cho bài toán cắt vật liệu trong ngành thép

Mã nguồn và kết quả thực nghiệm của báo cáo môn **Dự án công nghệ (INT3132)** — Trường Đại học Công nghệ, Đại học Quốc gia Hà Nội (UET-VNU).

- **Sinh viên thực hiện:** Nguyễn Việt Thắng
- **Giảng viên hướng dẫn:** PGS.TS. Trần Trọng Hiếu

## Tổng quan

Kho mã này bao gồm ba phần tương ứng với các chương kỹ thuật trong báo cáo:
1. **Bài toán cắt 1D có phần dư (`1d-tree/`):** tái hiện và đo tác động lỗi ghi đè `x_aux` trong heuristic cây `OptimizationTREE` của Bressan và cộng sự (2023); cài đặt lại đối chứng `RGR_L1` và đối chiếu với `FFD` thuần trên 1.000 instance.
2. **Mô hình MILP xẻ cuộn thép 1,5D (`1.5d-slitting/sp_milp/`, `kiem_tra_doc_lap/`):** dựng lại toàn bộ công thức (1)–(68) của Sierra-Paradinas và cộng sự (2024) bằng Gurobi 13 khi không có mã AMPL gốc; hệ thống kiểm chứng độc lập (luật vật lý, đột biến đối chứng, stress test và bản cài đặt thứ hai).
3. **Phương pháp matheuristic kết hợp (`1.5d-slitting/ket_hop/`):** mở rộng cơ chế rẽ nhánh bề rộng của TREE thành bộ sinh mẫu 1,5D (`tree15`), giải MILP chọn mẫu rút gọn, rồi ánh xạ qua LP cố định làm điểm khởi đầu cho MILP đầy đủ; kèm toàn bộ kịch bản và kết quả JSON của 132 lượt so sánh 5 bộ sinh mẫu (60 giây) và 76 lượt đối chứng A/B (72 lượt 300 giây trên 12 instance, 4 lượt 3.600 giây).

## Cấu trúc thư mục

```text
steel-cutting-optimization/
├── 1d-tree/
│   ├── x_aux_impact/              # Kiểm tra lỗi ghi đè x_aux trên 1.000 instance
│   └── rgrl1/                     # Cài đặt lại RGR_L1, FFD và bảng đối chiếu 10 nhóm
├── 1.5d-slitting/
│   ├── datasets/                  # Nơi đặt 12 instance tải từ Zenodo (xem README bên trong)
│   ├── sp_milp/                   # Mô hình MILP (1)-(68), bộ kiểm tra độc lập, kết quả 3.600 s
│   ├── kiem_tra_doc_lap/          # Bản cài đặt thứ hai đối chiếu nới lỏng LP & nghiệm nguyên
│   └── ket_hop/                   # Bộ sinh tree15, MILP chọn mẫu, đối chứng A/B và kết quả JSON
├── report-scripts/
│   ├── tables/                    # Kịch bản sinh bảng LaTeX từ file kết quả JSON/CSV
│   └── figures/                   # Mã nguồn matplotlib & TikZ vẽ các hình trong báo cáo
├── requirements.txt
└── .gitignore
```

## Cài đặt môi trường

Yêu cầu Python 3.11 trở lên (đã kiểm thử với Python 3.14) và giấy phép Gurobi 13 (miễn phí cho học thuật):

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Bài báo nền

1. G. M. Bressan, M. H. Pimenta-Zanon, F. Sakuray, "A tree-based heuristic for the one-dimensional cutting stock problem optimization using leftovers", *Materials*, vol. 16, no. 22, art. 7133, 2023. https://doi.org/10.3390/ma16227133 (cơ sở của phần `1d-tree/`).
2. M. Sierra-Paradinas, Ó. Soto-Sánchez, A. Alonso-Ayuso, F. J. Martín-Campo, M. Gallego, "On solving the 1.5-dimensional cutting stock problem with heterogeneous slitting lines allocation in the steel industry", *Computers & Industrial Engineering*, vol. 191, art. 110120, 2024. https://doi.org/10.1016/j.cie.2024.110120 (cơ sở của phần `1.5d-slitting/`).

## Dữ liệu bên thứ ba

Kho mã không đính kèm lại dữ liệu công bố của các nhóm tác giả gốc:
- **1.000 instance 1D (Bressan & cs., 2023):** tải kho `heuristictree` của nhóm tác giả vào `1d-tree/heuristictree-main/`.
- **12 instance 1,5D (Sierra-Paradinas & cs., 2023):** tải từ Zenodo (`https://doi.org/10.5281/zenodo.10123916`) và giải nén vào `1.5d-slitting/datasets/` theo hướng dẫn trong `1.5d-slitting/datasets/README.md`.

## Lệnh tái lập chính

### 1. Chương 2 — Lỗi `x_aux` và đối chiếu `RGR_L1` / `FFD`
```bash
python 1d-tree/x_aux_impact/p1_impact.py 1d-tree/heuristictree-main 1d-tree/x_aux_impact/impact_all.jsonl
python 1d-tree/x_aux_impact/p1_report.py 1d-tree/x_aux_impact/impact_all.jsonl 1d-tree/x_aux_impact/report_groups.json
python 1d-tree/rgrl1/make_instances_json.py 1d-tree/heuristictree-main/data/execution 1d-tree/rgrl1/instances_all.json
python 1d-tree/rgrl1/run_ffd_all.py
```

### 2. Chương 3 & 5 — Đối chiếu mô hình MILP với bản cài đặt thứ hai
```bash
python 1.5d-slitting/kiem_tra_doc_lap/clean_milp_verify.py
```

### 3. Chương 4 & 5 — So sánh 5 bộ sinh mẫu và đối chứng A/B
```bash
# Đo độ phủ trên 10 nghiệm Zenodo (không gọi Gurobi)
python 1.5d-slitting/ket_hop/so_bo_sinh.py phu

# Tổng hợp kết quả 132 lượt chọn mẫu (3 seed, 60 s) và 72 lượt đối chứng A/B (300 s, 12 instance)
python 1.5d-slitting/ket_hop/tong_hop_bo_sinh.py
python 1.5d-slitting/ket_hop/tong_hop_AB.py

# Chạy một lượt đối chứng A/B (ví dụ AS12, seed 1, ngân sách 300 s, 60 s chọn mẫu)
KD_OUT=khoi_dau_tree15 python 1.5d-slitting/ket_hop/khoi_dau.py AS12 1 300 60 tree15

# Chạy lại toàn bộ đối chứng A/B 300 s (5 instance khó, rồi 7 instance còn lại)
zsh 1.5d-slitting/ket_hop/chay_AB_cuoi.sh
zsh 1.5d-slitting/ket_hop/chay_AB_bay_bai.sh
```

### 4. Sinh lại bảng và hình của báo cáo (không cần Gurobi)
```bash
python report-scripts/tables/make_all_tables.py
python report-scripts/figures/ve_hinh_bao_cao.py
python report-scripts/figures/ve_hinh_ket_hop.py
```

## Ghi chú về nhật ký Gurobi

Kho mã chỉ kèm những nhật ký cần để vẽ hình và đối chiếu số liệu. Các dòng chứa thông tin giấy phép, email và đường dẫn máy cá nhân đã được lọc bỏ; phần còn lại giữ nguyên.
