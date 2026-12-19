# Đo ảnh hưởng lỗi `x_aux[...] = 1` trong heuristictree/tree.py (Bressan et al. 2023)

Chạy lại ngày 19/11/2026 trên 1000 instance trong `data/execution/1..10` của repo (commit f7d611d, giống hệt bản trên máy).
- `p1_impact.py REPO OUT.jsonl [nhóm...]`: chạy bản gốc (y hệt tree.py, chỉ bỏ ghi output.txt và thêm đo đạc) và bản sửa (hai chỗ `= 1` thành `+= 1`) trên từng instance; kiểm độc lập mọi pattern vừa thanh và cắt đủ đúng nhu cầu; tính lại phần thừa thật của từng thanh.
- `p1_report.py impact_all.jsonl report_groups.json`: bảng theo nhóm (summary_raw.txt).
- `impact_all.jsonl`: một dòng mỗi instance (số thanh, leftover/loss code ghi và thật, số thanh có pattern lỗi, cận dưới).

Định nghĩa: cận dưới = ceil(Σ l·d / L); thừa của một thanh là phế (loss) nếu nhỏ hơn chi tiết nhỏ nhất của instance, ngược lại là dư (leftover); GAP = trung bình |cận − giá trị| (công thức 6–8 của bài).
