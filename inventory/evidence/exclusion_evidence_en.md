# Exclusion evidence: dated excerpts from the project notebook (English translation)

Source: the project notebook `README.md` (Vietnamese, internal). Each item gives the date, the source line numbers, the original line(s) verbatim, and an English translation. Lines unrelated to recording, window or breath decisions are omitted; no line bearing on an outcome-dependent decision has been removed. Text in [square brackets] is an editorial note, not part of the source. Elisions inside a quoted line are marked [...] in the translation only; the original is quoted in full.

## E1 (normal_human, one- and two-plane adult recording): exclusion
Date: undated; precedes the 2026-11-03 entry. Source: README.md line(s) 107.

Original:

> E1_sens: β ∈ {1e-4,1e-3,1e-2} không khôi phục dao động 1pl 003 (HK/GN 0.24–0.25); 2pl 001 hp L-curve ở biên → loại 2pl.

Translation:

E1_sens: beta in {1e-4, 1e-3, 1e-2} does not restore the swing of 1pl 003 (HK/GN 0.24-0.25); 2pl 001 L-curve hp at the boundary -> 2pl excluded.

## E3 patient 7: exclusion
Date: 2026-11-09. Source: README.md line(s) 140.

Original:

> E3 v1 (Steve 2026-11-09, thorax, 20 s): P7 hỏng toàn bộ (GN hp ~1e-4 ở biên, misfit GN 0.55–0.67, HK 0.77–0.90, TV HK/GN ≈ 0; null khớp 0.02). P1: HR phát hiện ở biên dải (54–62/phút) → fc 0.67–0.72 Hz < họa âm 2 của thở; chỉ 3–7 nhịp; null 1.06/1.13 (b), 0.90/1.72 (c4) → thật chỉ ~1.2–2.5× null. Chỉ số trễ L theo PEEP: b −0.69, c1 −0.61, c2 +0.85, c3 +1, c4 +1, d1 +1, d2 −0.29, d3 −1, d4 −1 → Spearman ρ +0.89 (p 0.003); đảo dấu ở PEEP 18→20 trên cả nhánh tăng lẫn giảm; null L −0.04/−0.09.

Translation:

E3 v1 (Steve 2026-11-09, thorax, 20 s): P7 fails completely (GN hp ~1e-4 at the boundary, GN misfit 0.55-0.67, HK 0.77-0.90, TV HK/GN ~ 0; null matches 0.02). P1: HR detected at the band edge (54-62/min) -> fc 0.67-0.72 Hz < 2nd respiratory harmonic; only 3-7 breaths; null 1.06/1.13 (b), 0.90/1.72 (c4) -> real only ~1.2-2.5x null. Lag index L by PEEP: [values]; Spearman rho +0.89 (p 0.003); sign reversal at PEEP 18->20 on both limbs; null L -0.04/-0.09. [Outcome values of P1 were available when P7 was excluded.]

## E3 patient 7: diagnostics behind the exclusion
Date: 2026-11-09 (between the v1 and v2 entries). Source: README.md line(s) 142, 143.

Original:

> diag_E3_quality: P1 sai số thuận nghịch 0.019–0.028, VNR 6–16; "HR" 45–52/phút với độ nổi 13–26 thực ra là họa âm 2–3 của nhịp thở (RR 15 → 47 ≈ 3·RR; RR 26 → 52 = 2·RR) → không thấy đỉnh tim. P7: thuận nghịch 0.023–0.035, VNR 5–9 (chất lượng tương đương P1) nhưng hp L-curve ~1e-4 (biên) với mọi mô hình; misfit ở λ cố định không phân biệt được mô hình. → diag_E3_p7.m (hoán vị hàng dữ liệu: dịch vòng k và đảo chiều đánh số; cH, eT).
> diag_E3_p7: eT (tỉ lệ mẫu thông khí trong 30 vector suy biến chính của J) P1 0.96, P7 0.43–0.58 ở mọi ánh xạ/mô hình (ngẫu nhiên 0.38); ánh xạ điện cực không phân biệt được (ngực gần tròn). → diag_E3_p7b.m: thêm không gian Jacobian dịch chuyển điện cực.

Translation:

diag_E3_quality: P1 reciprocity error 0.019-0.028, VNR 6-16; the 'HR' of 45-52/min with prominence 13-26 is the 2nd-3rd harmonic of the breathing rate -> no cardiac peak. P7: reciprocity 0.023-0.035, VNR 5-9 (quality comparable to P1) but L-curve hp ~1e-4 (boundary) for every model; misfit at fixed lambda does not discriminate the models. -> diag_E3_p7.m. / diag_E3_p7: eT (fraction of the ventilation pattern in the 30 leading singular vectors of J) P1 0.96, P7 0.43-0.58 for every mapping/model (random 0.38); electrode mappings indistinguishable (near-circular thorax). -> diag_E3_p7b.m adds the electrode-movement Jacobian.

## E5b: first results, and the historical exclusion of g08-c017 PEEP10 inc
Date: 2026-11-10. Source: README.md line(s) 152, 153, 154.

Original:

> E5b (Steve 2026-11-10, 39 null): p95 |C| 1.04 %TV, |z| 2.73, PV 5.27 %TV. PV thật 1.1–4.1 %TV: KHÔNG vượt null. Tương phản thời điểm C (đạt cả p95 gộp lẫn > max |C| 3 null của chính cửa sổ):
> bình thường: ZEEP −1.37 (g08), −1.17 (g10); PEEP25 −2.10, −2.14 → vùng bụng trễ;
> rửa phổi: ZEEP +1.23 (z +3.9), +1.30 (z +3.3) → vùng lưng trễ, lặp lại ở 2 con, ngược dấu với phổi bình thường; PEEP25 −0.31, −0.01 (mất); PEEP10 giảm −1.81, −1.22. g08-c017 PEEP10 tăng +1.51 nhưng null cùng cửa sổ tới −2.43 → loại. Null C lệch nhẹ âm (~−0.3).

Translation:

E5b (Steve 2026-11-10, 39 nulls): p95 |C| 1.04 %TV, |z| 2.73, PV 5.27 %TV. Real PV 1.1-4.1 %TV: does NOT exceed the null. Timing contrast C (passing both the pooled p95 and > max |C| of the 3 own-window nulls): normal: ZEEP -1.37 (g08), -1.17 (g10); PEEP25 -2.10, -2.14 -> ventral region later; lavaged: ZEEP +1.23 (z +3.9), +1.30 (z +3.3) -> dorsal region later, repeated in 2 animals, opposite sign to normal lung; PEEP25 -0.31, -0.01 (lost); PEEP10 dec -1.81, -1.22. g08-c017 PEEP10 inc +1.51 but the null of the same window reaches -2.43 -> excluded. Null C slightly negative (~-0.3).

## E5b: confounding found and level L5 added (post hoc amendment)
Date: 2026-11-10 (entry 'fixes after checking the figures'). Source: README.md line(s) 160.

Original:

> E5b: 3 cửa sổ thiếu là do thiết kế (< 2 nhịp sau khi bỏ nhịp đầu): g08-c003 PEEP10 dec (1), g10-c005 PEEP10 inc (1) và dec (1). Nhiễu loạn phát hiện: ZEEP của phổi bình thường là ZEEP CUỐI (đoạn 11, sau giảm PEEP) còn của phổi rửa là ZEEP ĐẦU (đoạn 1) → so sánh dấu C ở ZEEP lẫn với lịch sử huy động. Thêm mức L5 'ZEEP end' (chỉ chạy mới g08-c017: 6 nhịp; g10-c019 chỉ 1 nhịp).

Translation:

E5b: the 3 missing windows are by design (< 2 breaths after dropping the first): g08-c003 PEEP10 dec (1), g10-c005 PEEP10 inc (1) and dec (1). Confound found: the ZEEP of normal lung is END ZEEP (segment 11, after the PEEP decrement) while that of lavaged lung is START ZEEP (segment 1) -> the comparison of the sign of C at ZEEP is mixed with recruitment history. Level L5 'ZEEP end' added (only new run g08-c017: 6 breaths; g10-c019 only 1 breath).

## E5b: L5 results and the historical exclusion of g10-c019 PEEP10 dec
Date: 2026-11-11. Source: README.md line(s) 165.

Original:

> E5b L5: g08-c017 (rửa) ZEEP cuối C −0.78 (z −1.0), dưới p95 → ZEEP đầu +1.23 so với ZEEP cuối −0.78: dấu C ở phổi rửa phụ thuộc lịch sử huy động; so sánh rửa/bình thường ở "ZEEP" trước đây bị nhiễu. Hiệu chuẩn mới (42 null): p95 |C| 0.91, |z| 2.69, PV 5.21. g10-c019 PEEP10 dec giờ bị loại ở sát ngưỡng (null riêng −0.91).

Translation:

E5b L5: g08-c017 (lavaged) end ZEEP C -0.78 (z -1.0), below p95 -> start ZEEP +1.23 vs end ZEEP -0.78: the sign of C in lavaged lung depends on recruitment history; the earlier lavaged/normal comparison at 'ZEEP' was confounded. New calibration (42 nulls): p95 |C| 0.91, |z| 2.69, PV 5.21. g10-c019 PEEP10 dec now excluded near the threshold (own null -0.91).

## Data survey: recordings not used
Date: 2026-11-11. Source: README.md line(s) 173.

Original:

> Khảo sát dữ liệu (Data\): chưa dùng — pig_2003 (if-peep-acute-lung-injury, Frerichs 2003: 1 lợn, rửa vs surfactant, PEEP tăng/giảm, 115 s, 13 fps, RR 42/phút); baby2 CHB_CONV05-ref (trẻ 25 kg ALI, thở máy thường PEEP 7 RR 12, 102 s, 13 fps, 104 phép đo/khung); Draeger healthy (PulmoVista, 20 fps, 60 s: 6 nhịp + nín thở cuối thở ra ~10 s + cuối hít vào ~9 s); healthy_human Swisstom 2014 (28 fps, 32 điện cực, nín thở); Midas Ventom 2024 (19.8 fps, nín thở); pig_data goev354003–008 = gh_pleural_cavity (Hahn 2006, tràn khí/dịch màng phổi, nhãn đoạn chưa rõ); normal_human 1pl/2pl = dữ liệu E1. Chưa tải (thiết bị bị chặn mạng): if-neonate-ventilated (sơ sinh thở máy, cùng máy/điện cực với ca sơ sinh), chb_hfov_porcine (44 fps, có 30 s thở máy thường), CHB_CONV05 5 phút (hút đờm).

Translation:

Data survey (Data\): unused - pig_2003 (if-peep-acute-lung-injury, Frerichs 2003: 1 pig, lavage vs surfactant, PEEP up/down, 115 s, 13 fps, RR 42/min); baby2 CHB_CONV05-ref (25 kg child ALI, conventional ventilation PEEP 7 RR 12, 102 s, 13 fps, 104 measurements/frame); Draeger healthy [...]; healthy_human Swisstom 2014 [...]; Midas Ventom 2024 [...]; pig_data goev354003-008 = gh_pleural_cavity (Hahn 2006, pneumothorax/pleural effusion, segment labels unclear); normal_human 1pl/2pl = E1 data. Not downloaded (device network blocked): if-neonate-ventilated (ventilated neonate, same device/electrodes as the neonate case), chb_hfov_porcine (44 fps, includes 30 s conventional ventilation), CHB_CONV05 5 min (suctioning). [No reason for not using the listed recordings is given.]

## E7: Swisstom and Midas are the same person
Date: 2026-11-13. Source: README.md line(s) 195.

Original:

> run_E7_healthy: vòng qua 3 bộ (draeger đã xong → E7_results_draeger.mat, đổi tên từ E7_results.mat; swisstom 28.1 fps 32 điện cực skip 4, adult_male_32el_lungs (netgen dựng lần đầu); midas 19.8 fps). Swisstom và Midas là CÙNG một người (trang EIDORS) → 2 người, 3 máy. Hai bộ mới chạy real + null ở ~10 fps. Hướng điện cực: 4 ứng viên (e1 trước/sau × chiều), theo bản đồ tim. Mỗi bộ một file kết quả, bộ đã xong được bỏ qua.

Translation:

run_E7_healthy: [...] Swisstom and Midas are the SAME person (EIDORS page) -> 2 persons, 3 devices. [...]

## E7 Swisstom: exclusion
Date: 2026-11-14 (entry 'E7 v4'). Source: README.md line(s) 208.

Original:

> Swisstom: rotate / no_rotate cho cùng misfit GN 0.809 → thứ tự phép đo không phải nguyên nhân; misfit HK vẫn 0.65, null nín thở 3.50 > thật 1.74 → LOẠI khỏi kết luận định lượng (mô hình 32 điện cực thư viện không khớp đai Swisstom).

Translation:

Swisstom: rotate / no_rotate give the same GN misfit 0.809 -> the measurement order is not the cause; HK misfit still 0.65, breath-hold null 3.50 > real 1.74 -> EXCLUDED from quantitative conclusions (the library 32-electrode model does not fit the Swisstom belt).

## Other evidence in this folder

- `E5b_L5.log`: the run log that prints the reason for each E5b slot that was not analysed.
- `excluded_recordings.tex`: the section 'Excluded Recordings' of the previous supplementary material (lines 119-150 of `submission/supplementary.tex`).
