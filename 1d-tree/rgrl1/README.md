# Cài đặt lại baseline RGR_L1 cho bài 1 (Bressan, Pimenta-Zanon, Sakuray, Materials 2023, 16, 7133)

Ngày: 26/11/2026. Dữ liệu: 1000 instance của repo `heuristictree` (10 nhóm × 100, L = 1188).

## Kết luận ngắn

1. **Không có mã công khai của RGR_L1** (repo `heuristictree` không chứa; bài gốc Cherri, Arenales, Yanasse 2009, EJOR 196:897–908 nằm sau paywall, chưa đọc toàn văn). Tôi cài lại từ mô tả thứ cấp: `rgrl1.py`.
2. **Bản cài đặt đầy đủ (LP lặp + làm tròn + FFD_L) mạnh hơn nhiều so với RGR_L1 trong bài.** Trên 48 instance (12 đầu của nhóm 1–4) nó đạt cận dưới số thanh ở 48/48 instance (GAPbar = 0) và loss trung bình chỉ 0,9–1,8 mỗi instance. RGR_L1 trong bài có GAPbar 1,12–4,42 và loss 136–3286. Ngưỡng chất thải chấp nhận ρ ∈ {0,005; 0,02; 0,05} và chi phí LP (chất thải hay số thanh) không đổi số thanh (240/240 lượt chạy đạt cận dưới), nên sai khác không nằm ở các lựa chọn đó.
3. **Số liệu RGR_L1 trong bài khớp với FFD thuần (không LP) cộng đúng 1 thanh.** Trên cả 1000 instance, FFD thuần cho GAPbar = 0,12 / 0,58 / 0,14 / 0,79 / 0,18 / 0,92 / 0,18 / 1,22 / 0,69 / 3,42 (nhóm 1–10). Bảng 5 của bài là 1,12 / 1,58 / 1,14 / 1,80 / 1,19 / 1,92 / 1,18 / 2,22 / 1,69 / 4,42: lệch đúng 1,00 (±0,01) ở cả 10 nhóm. Số thanh trung bình (Bảng 2) cũng lệch +1,00 (±0,01).
4. **Kiểm tra bảo toàn vật liệu** (số thanh × L − (loss + leftover) phải bằng Σ l·d trung bình của instance): ở các nhóm 1, 3, 5, 7, 9, hàng RGR_L1 trong bài lệch đúng 1188,0 = L so với Σ l·d thật. Tức số thanh của RGR_L1 trong bài lớn hơn đúng 1 thanh so với số thanh tương ứng với loss và leftover được báo cáo. Nguyên nhân (đếm thừa một thanh?) là suy luận, chưa kiểm chứng vì không có mã của tác giả.

## Các file

| File | Nội dung |
|---|---|
| `rgrl1.py` | RGR_L1 cài lại: LP (sinh cột Gilmore–Gomory, HiGHS, knapsack numba) → làm tròn lên có kiểm tra khả thi theo tần suất giảm dần (RAG-1) → giữ pattern có chất thải chấp nhận được → lặp → FFD_L (FFD + thiết kế lại bằng knapsack) cho phần dư. Tùy chọn: `rho`, `lp_cost` (`waste`/`bars`), `lp_rounds`, `round_mode`, `finish` |
| `ffd.py` | FFD thuần, lặp pattern tối đa, tính chỉ số trong numba (chạy 1000 instance trong dưới 1 giây) |
| `run_ffd_all.py` | Tái tạo `ffd_all.csv` và `compare_paper_vs_ffd.csv` (đã kiểm tra: tái tạo giống hệt) |
| `make_instances_json.py` | Gom 1000 `class_k.dat.tar.gz` thành `instances_all.json` |
| `calib.py`, `calib.jsonl` | Thử ρ và `lp_cost` trên 12 instance đầu của nhóm 1–4 và 4 instance đầu của nhóm 5–6 (chạy dở: 248/280 lượt, nhóm 5–6 quá chậm, đã dừng) |
| `variants.py`, `variants.jsonl` | 5 biến thể yếu hơn (1 lần LP, làm tròn lên/xuống, FFD hoặc FFD_L, không LP) trên 12 instance đầu của nhóm 1–4 |
| `ffd_all.csv` | FFD thuần trên 1000 instance (bars, loss, leftover, lb, bal = sai số bảo toàn vật liệu, đều 0) |
| `compare_paper_vs_ffd.csv` | Bảng so sánh với Bảng 2, 3, 5 của bài |
| `instances_all.json` | 1000 instance đã gom (file dẫn xuất, 7 MB) |

## Bảng đối chiếu (trung bình 100 instance/nhóm)

| Nhóm | bar bài | bar FFD | GAPbar bài | GAPbar FFD | loss bài | loss FFD | leftover bài | leftover FFD |
|---|---|---|---|---|---|---|---|---|
| 1 | 21,88 | 20,88 | 1,12 | 0,12 | 135,8 | 139,9 | 599,6 | 595,5 |
| 2 | 107,72 | 106,72 | 1,58 | 0,58 | 646,4 | 679,3 | 693,4 | 681,4 |
| 3 | 60,70 | 59,70 | 1,14 | 0,14 | 196,7 | 201,4 | 525,8 | 521,1 |
| 4 | 276,11 | 275,10 | 1,80 | 0,79 | 864,4 | 903,2 | 637,6 | 610,3 |
| 5 | 141,68 | 140,67 | 1,19 | 0,18 | 232,2 | 239,6 | 625,1 | 605,8 |
| 6 | 649,22 | 648,22 | 1,92 | 0,92 | 1010,6 | 1090,3 | 699,7 | 659,1 |
| 7 | 300,02 | 299,02 | 1,18 | 0,18 | 294,7 | 303,5 | 570,6 | 561,8 |
| 8 | 1393,22 | 1392,22 | 2,22 | 1,22 | 1260,8 | 1431,7 | 676,5 | 589,0 |
| 9 | 1195,36 | 1194,36 | 1,69 | 0,69 | 814,8 | 850,3 | 628,2 | 592,7 |
| 10 | 5631,52 | 5630,52 | 4,42 | 3,42 | 3286,3 | 4076,0 | 1022,9 | 598,7 |

Loss của bài thấp hơn FFD thuần 3–19% (nhóm 10: 19%), leftover cao hơn 4–424. Phần này FFD thuần chưa khớp hoàn toàn; có thể bản của tác giả có một bước thiết kế lại giống FFD_L, nhưng bản FFD_L cài lại của tôi (kể cả khi chỉ giải LP một lần) giảm loss quá mạnh so với bài (xem bảng dưới) nên chưa xác định được.

## RGR_L1 cài lại so với FFD thuần, cùng 12 instance đầu mỗi nhóm

| Nhóm | GAPbar RGR_L1 đầy đủ | GAPbar RGR_L1 một lần LP | GAPbar FFD | loss RGR_L1 đầy đủ | loss RGR_L1 một lần LP | loss FFD |
|---|---|---|---|---|---|---|
| 1 | 0,00 | 0,00 | 0,08 | 1,75 | 8,5 | 150,7 |
| 2 | 0,00 | 0,00 | 0,42 | 1,00 | 12,2 | 625,2 |
| 3 | 0,00 | 0,08 | 0,33 | 0,92 | 20,2 | 204,5 |
| 4 | 0,00 | 0,00 | 0,75 | 1,17 | 31,3 | 893,7 |

"Đầy đủ" = lặp (LP → làm tròn → cập nhật nhu cầu dư) đến khi không nhận thêm pattern nào, rồi FFD_L; `rho` = 0,005, `lp_cost` = `waste` (`calib.jsonl`). "Một lần LP" = `lp_rounds=1` (biến thể A trong `variants.jsonl`). Mọi lời giải được kiểm tra: pattern vừa thanh, sản xuất đúng bằng nhu cầu. Thời gian bản đầy đủ: 0,7–0,8 s (nhóm 1–2), 2–5 s (nhóm 3–4), khoảng 30–40 s (nhóm 5), 46 s cho một instance nhóm 7; nhóm 9–10 chưa thử vì quá chậm.

## Giới hạn

- RGR_L1 cài lại từ mô tả thứ cấp, **chưa đọc Cherri et al. 2009 toàn văn**; ngưỡng chất thải chấp nhận, thứ tự làm tròn và thủ tục FFD_L là suy đoán hợp lý, không phải bản gốc.
- Bản LP đầy đủ mới chạy cho 12 instance đầu của nhóm 1–4 (và vài instance lẻ ở nhóm 5, 7, 8). Chưa có số liệu cho nhóm 6–10.
- Việc FFD + 1 thanh khớp Bảng 2 và 5 trên cả 10 nhóm là bằng chứng mạnh về mặt số học, nhưng nguyên nhân thật chỉ xác nhận được khi có mã của tác giả.
- Hàng cây (OptimizationTREE) trong bài cũng lệch nhẹ khi kiểm tra bảo toàn vật liệu (28–114 đơn vị, tương đương 0,02–0,10 thanh mỗi instance); chưa tìm nguyên nhân.
