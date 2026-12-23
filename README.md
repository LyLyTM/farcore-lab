# farcore-lab

Coreset cho truy vấn điểm xa nhất trong hình vuông, theo hướng bài
"Optimal Coreset for Approximate Farthest-Neighbor Queries in a Simple
Polygon" của Benjamin Banilower và Nodari Sitchinava
(arXiv:2612.36081, nộp 22/12/2026). Abstract khẳng định: với đa giác
đơn và tập điểm hữu hạn `P` trong đó, tồn tại tập con `C` kích thước
`O(eps^-1/2)` sao cho mọi truy vấn `q` trong đa giác có điểm xa nhất
trong `C` đạt ít nhất `(1-eps)` lần khoảng cách trắc địa tới điểm xa
nhất trong `P`, cải thiện cận `O(eps^-2)` trước đó, độc lập số điểm
và số đỉnh đa giác; cận dưới `Omega(eps^-1/2)` khớp ngay cả khi đa
giác là hình vuông.

Chỉ đọc abstract nên lab này **không** tái lập chứng minh của bài báo.
Đây là tái dựng tường minh ở trường hợp hình vuông (trắc địa =
Euclid) ở quy mô kiểm chứng được trọn vẹn:

- Điểm hữu tỉ (`Fraction`), khoảng cách bình phương chính xác; điều
  kiện `(1-eps)` thành `max_C d^2 >= (1-eps)^2 max_P d^2` trên tập
  truy vấn hữu hạn.
- Điểm trên đường tròn hữu tỉ (bộ ba Pythagore): mỗi ứng viên bao phủ
  một cung truy vấn đối cực liên tục, nên coreset tối thiểu khi truy
  vấn là chính `P` được giải chính xác bằng DP cung tròn, đối chiếu
  vét cạn tập con và branch-and-bound set cover; cận dưới bằng đóng
  gói chứng nhân (các truy vấn có tập ứng viên rời nhau từng đôi một
  cần các điểm coreset khác nhau).
- Đường tròn liên tục: công thức đóng cho `m` điểm cách đều và cửa sổ
  chứng nhân cho cận dưới cùng hằng số.
- Bao lồi, góc hình vuông, đoạn thẳng, biên không góc, cung tròn,
  điểm ngẫu nhiên, greedy set cover đối chiếu tối ưu chính xác.
  Thư viện chuẩn thuần.

## Phát hiện chính (benchmark 8 bảng, test 22 ca)

- **Hằng số khớp ở trường hợp đường tròn**: `m` điểm cách đều trên
  đường tròn nội tiếp có tỉ số xấu nhất trên **mọi** truy vấn trong
  hình vuông đúng `cos(pi/(2m))` — truy vấn bán kính `r`, lệch góc đối
  cực `delta` cho tỉ số bình phương
  `(r^2+R^2+2rR cos delta)/(r+R)^2`, đạo hàm tỉ lệ `(r-R)(1-cos delta)`
  nên cực tiểu tại `r = R` (truy vấn trên đường tròn), `delta` xấu
  nhất `pi/m`. Vậy `m(eps) ~ pi/sqrt(8 eps)`: `eps = 0,01/0,001/0,0001`
  cần `m = 12/36/112`, `m*sqrt(eps)` quanh `1,12–1,20` so hằng số
  `pi/sqrt(8) = 1,111`; độ dốc log-log đo được `-0,485`. Cửa sổ chứng
  nhân (truy vấn trên đường tròn chỉ được phục vụ bởi điểm coreset
  trong cửa sổ góc nửa-rộng `2 arccos(1-eps)` quanh điểm đối cực) cho
  cận dưới `pi/(2 arccos(1-eps))` — **cùng hằng số** `pi/sqrt(8 eps)`
  khi `eps -> 0` (tại `eps = 0,001`: cận dưới 35,12 so `m = 36`).
  Cận cũ `eps^-2` tại `eps = 0,001` là `10^6` so 36 điểm thật.
- **Chính xác trên đường tròn hữu tỉ** (`c <= 65`, `N = 92` điểm, truy
  vấn = `P`): coreset tối thiểu `3/4/5/8/11/16/24/32` tại
  `eps = 0,2/0,1/0,05/0,02/0,01/0,005/0,002/0,001`.
  Đóng gói chứng nhân chạm tối ưu tại `eps <= 0,005` (16/16, 24/24,
  32/32) và gần chạm ở trên (9 so 11 tại `eps = 0,01`).
  **Greedy set cover thua rõ** khi khoảng cách điểm không đều:
  16 so 11 tại `eps = 0,01`, 12 so 8 tại `eps = 0,02`, 8 so 5 tại
  `eps = 0,05` — cover size dao động 7–10/10–13/17–22 nên chọn tham
  lam theo cover lớn nhất phá tính cách đều mà tối ưu cần.
- **Hiệu ứng `P` hữu hạn**: với `c <= 25` (`N = 36`), `eps = 0,005`
  cần tới 20 điểm (hơn cả `N = 92` cần 16) vì một số truy vấn chỉ có
  đúng 1 ứng viên phục vụ đủ (cover size min = 1) — điểm đối cực cô
  lập ép phải lấy; `eps = 0,01` cần 12 so 11. Coreset nhỏ chỉ xuất
  hiện khi `P` đủ dày quanh đường tròn; `P` thưa tự nó là vật cản.
- **Hình dạng quyết định hơn số điểm**: `P` = 4 góc thì `|C| = 2` hay 3
  đều kẹt tỉ số đúng `1/sqrt(2) = 0,7071` (truy vấn tại góc đối diện
  góc thiếu), phải đủ 4 góc mới hơn được; nhưng `P` = lưới 11x11 chứa
  góc thì 4 góc cho tỉ số đúng 1, và `P` trên một đoạn thẳng thì 2 đầu
  mút cho tỉ số đúng 1. Biên 12 điểm **không góc** cách góc `off`:
  coreset 4 điểm tốt nhất đạt 0,9267/0,9631/0,9818/0,9965 tại
  `off = 0,25/0,1/0,05/0,01` — tiến tới 1 nhưng không bao giờ bằng 1.
  Điểm trong không bao giờ là điểm xa nhất duy nhất (kiểm chứng chính
  xác), nên chỉ đỉnh bao lồi mới là ứng viên.
- **Ngẫu nhiên thì dễ**: 200 điểm đều trong vuông, bao lồi chỉ 12–14
  đỉnh, coreset tối thiểu trên lưới truy vấn 21x21 là 4 điểm tại
  `eps = 0,05` cho cả 5 seed, tối đa 7 tại `eps = 0,005`; greedy khớp
  tối ưu mọi ca ngẫu nhiên này (khác hẳn đường tròn hữu tỉ).
- **Miền truy vấn làm đẹp giả tạo**: `m` chẵn cách đều, truy vấn chỉ
  trong `C` cho tỉ số đúng 1 (điểm đối cực có sẵn), truy vấn trong
  `P` 60 điểm cho 0,9945 tại `m = 12`, trong khi truy vấn liên tục
  trên đường tròn/hình vuông cho 0,9914 — đánh giá coreset chỉ trên
  chính tập điểm sẽ thổi phồng chất lượng.
- **Cung càng nhỏ càng dễ, trừ cung 3/4**: tỉ số tại `k = 4` là
  0,9239 (tròn đầy và 3/4 tròn), 0,9659 (nửa tròn), 0,9914 (1/4 tròn);
  nhưng `k = 2` của cung 3/4 sụp xuống 0,3827 — hai đầu mút kề nhau để
  hở cả một góc phần tư đối diện. Xoá 1 điểm khỏi coreset cách đều
  làm khe góc lớn nhất gấp đôi và `eps` phình đúng ~4 lần
  (3,93 tại `m = 6` tới 4,00 tại `m >= 24`): coreset tối ưu không có
  dư thừa, mất một điểm là mất hai bậc `eps` theo hệ số.

Giới hạn: chỉ trường hợp hình vuông/Euclid và chỉ đọc abstract; phần
đa giác đơn tổng quát (trắc địa vòng qua đỉnh lõm) chưa chạm. Số
chính xác là trên tập truy vấn hữu hạn ghi rõ từng bảng; công thức
liên tục chỉ cho đường tròn nội tiếp với `P` là toàn bộ đường tròn.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test, ~11 giây
python3 -m benchmarks.bench             # 8 bảng, ~28 giây
```

## English summary

Exact small-scale experiments around farthest-neighbor coresets in a
square (arXiv:2612.36081, abstract only; the paper's proof for simple
polygons is not reproduced). Rational points with exact squared
distances, Pythagorean points on the unit circle whose cover sets are
antipodal arcs (minimum coreset by exact circular arc DP, checked
against brute force and set-cover branch-and-bound), witness-packing
lower bounds, hull reduction, and greedy comparisons. For `m` equally
spaced points on the inscribed circle the worst ratio over all queries
in the square is exactly `cos(pi/(2m))`, so `m(eps) ~ pi/sqrt(8 eps)`
(12/36/112 points at eps = 1e-2/1e-3/1e-4), and antipodal witness
windows give a lower bound with the same constant. On 92 rational
circle points the exact minima are 3/4/5/8/11/16/24/32 for
eps = 0.2..0.001, witness packing is tight for eps <= 0.005, but
greedy set cover loses badly (16 vs 11 at eps = 0.01) because uneven
spacing breaks the equal-gap structure. Sparse point sets are their
own obstruction (36 rational points need 20 coreset points at
eps = 0.005, more than the denser 92-point set), four corners need all
four points to beat ratio `1/sqrt(2)`, while grids containing corners
and segments are exact with 4 and 2 points; 200 random points need
only 4–7. Evaluating queries only on the point set itself inflates
quality (ratio 1.0 vs 0.9914 continuously at m = 12), and deleting one
point from an optimal equally spaced coreset quadruples eps.
