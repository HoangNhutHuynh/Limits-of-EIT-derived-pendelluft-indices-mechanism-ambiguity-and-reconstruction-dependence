# Exclusion inventory, bản 2 (2026-12-09, sau vòng 12)

`exclusion_inventory.csv` (96 dòng) là **sổ quyết định đa cấp** (multi-level decision ledger), không phải bảng một dòng cho mỗi đơn vị. Có dòng ở cấp recording file, window, analysis level, breath (tổng hợp theo bản ghi), null realization và kết quả cũ bị thay thế. Danh sách nhịp chi tiết của E2, E3, E5b, E7 nằm trong `G4_results/G4_*_breaths.csv`; số nhịp E5b theo từng segment nằm trong `qc_R12_E5b_segments.csv` sau khi chạy `qc_R12.m`.

Trường mới so với bản 1: `availability_note` (dữ liệu có sẵn lúc phát triển hay chỉ có bây giờ). Bằng chứng trong nhật ký dự án được trích thành `evidence/exclusion_evidence_en.md`: mỗi mục có ngày, số dòng, nguyên văn tiếng Việt và bản dịch tiếng Anh. Nhật ký nội bộ đầy đủ không gửi kèm. Lý do nào không có nguồn thì ghi `not recorded`.

## 1. Phân loại

| Category | Nghĩa | Số dòng |
|---|---|---|
| included | Có trong phân tích chính | 38 |
| qc flag | Có trong phân tích chính, kèm cờ QC | 4 |
| by design | Không phân tích do quy tắc (< 2 nhịp, segment trùng, nhịp không trọn, nhịp chạm hold, nhịp E5b theo cấp tổng hợp) | 13 |
| exclusion | Đã thử rồi loại sau khi xem kết quả (P7 ×7, Swisstom, E1 ×2) | 10 |
| post hoc amendment | Thêm mức L5 của E5b sau khi đã có kết quả L1–L4 | 1 |
| historical exclusion overridden | Ghi chép cũ loại khỏi kết luận timing, G4 giữ lại (g08-c017_L2, g10-c019_L4) | 2 |
| not attempted | Mỗi dòng là một file trong `Data/` chưa từng phân tích | 18 |
| superseded | Kết quả cũ bị thay thế | 4 |
| sensitivity subset | Tập con hoặc phương pháp dùng cho phân tích độ nhạy | 3 |
| reference condition / reference outside pools | Hold E7; null async, RC và injection của E2 | 3 |

## 2. Số đơn vị (phân tích chính)

| Dataset | Đối tượng | Bản ghi | Cửa sổ / slot | Nhịp |
|---|---|---|---|---|
| E2 sơ sinh | 1 | 1 / 1 | toàn bản ghi (220 frame) | 9 |
| E3 trẻ ARDS | 1 giữ (P7 loại) | 9 / 9 của P1; 7 của P7 đã thử và loại; 1007_a chưa thử | 9 cửa sổ: 7 cửa sổ dài 520 frame (40.00 s), d3 dài 413 frame (31.77 s), d4 dài 370 frame (28.46 s), tính ở 13 fps giả định | 99 |
| E5b lợn con | 2 con, mỗi con 3 trạng thái lặp | 6 / 6 | 30 analysis slot (6 file × 5 nhãn), 24 cửa sổ giữ; trong 6 slot không phân tích, 2 slot trùng segment 11 | 123 |
| E7 người khỏe | 2 người | 2 / 3 (Swisstom loại; cùng người với Midas) | Dräger 6, Midas 12 cửa sổ hold (tham chiếu) | tidal 6 / 8 (Dräger), 9 / 10 (Midas) |

Tổng 246 nhịp được phân tích, từ 6 trường hợp không đồng nhất (1 sơ sinh, 1 trẻ, 2 lợn con, 2 người lớn). Đây không phải 246 quan sát độc lập.

Null pool của E2: pool54 gồm 18 nhịp in-phase, 18 nhịp model mismatch và 18 nhịp gradient (p95 tổng 1.6879 %TV). Pool36 gồm 18 nhịp in-phase và 18 nhịp model mismatch (p95 1.5183 %TV).

## 3. Các quyết định hậu nghiệm (nêu trong Limitations)

| Quyết định | Ngày | Đã xem kết quả trước khi quyết định | Bằng chứng |
|---|---|---|---|
| Loại E1 (một mặt phẳng và hai mặt phẳng) | trước 2026-11-03 | có | notebook dòng 107; Supplement |
| Loại E3 P7 | 2026-11-09 | có | notebook dòng 140, 142, 143; Supplement |
| Loại g08-c017 PEEP10 inc khỏi kết luận timing (G4 giữ lại) | 2026-11-10 | có | notebook dòng 154 |
| Thêm mức L5 (ZEEP end) cho E5b | 2026-11-10 | có | notebook dòng 152–154, 160, 165 |
| Loại g10-c019 PEEP10 dec khỏi kết luận timing (G4 giữ lại) | 2026-11-11 | có | notebook dòng 165 |
| Loại Swisstom | 2026-11-14 | có (có so sánh null với dữ liệu thật) | notebook dòng 208; Supplement |

Các tiêu chí loại này hình thành trong quá trình phát triển HK, trước khi qGN trở thành ước lượng chính. Chúng không phải tiêu chí chọn bản ghi đặt trước mà không biết kết quả.

## 4. Kết quả `qc_R12.m` (2026-12-09 19:45)

**E3 1001_d4 (R12-05): đóng.** Cả 20 jump frame nằm ở frame 88–357 và có độ lớn 10.0–11.3 lần median, tức chỉ vừa vượt ngưỡng báo cáo 10 lần. Không frame nào nằm trong cửa sổ phân tích 411–780. Không cần flag hay phân tích độ nhạy cho bước này.

**E5b (R12-06): 335 nhịp được phân đoạn trong 6 bản ghi, phân bổ như sau:**

| Nhóm | Nhịp |
|---|---|
| Giữ trong 24 cửa sổ phân tích | 123 |
| Nhịp đầu sau mỗi bước PEEP, bỏ theo quy tắc | 24 |
| Segment ứng viên còn < 2 nhịp sau khi bỏ nhịp đầu (g08-c003 seg 9; g10-c005 seg 3, 9; g10-c019 seg 11; segment 1 của hai file bình thường, nơi ZEEP chuyển sang segment 11) | 12 |
| Segment 2, 4, 5, 7, 8, 10 (các mức PEEP nằm giữa năm mức được phân tích, ở cả hai nhánh) | 176 |
| **Tổng** | **335** |

Số nhịp giữ của từng slot khớp G4: script assert cả 24 cửa sổ. Bảng theo slot: `qc_R12_E5b_slots.csv`; theo segment: `qc_R12_E5b_segments.csv`.

## 5. Còn mở

1. Lý do `1007_a` không có trong danh sách file của E3: `not recorded`.
2. Lý do không phân tích pig_2003, pig_data, baby2: `not recorded`. if-neonate-ventilated chưa tải được lúc khảo sát ngày 2026-11-11; ngày tải `not recorded`.
3. Năm mức phân tích của E5b được chọn trước hay sau khi xem kết quả E5 toàn nghiệm pháp: `not recorded`. Riêng mức L5 là hậu nghiệm (mục 3).
