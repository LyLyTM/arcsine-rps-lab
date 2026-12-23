# arcsine-rps-lab

Phòng thí nghiệm chính xác quy mô nhỏ cho **chu trình kéo–búa–bao của
các luật arcsine**: tung đồng xu công bằng `n` lần, ghi bốn con số —
thời gian mặt ngửa dẫn trước, thời điểm dẫn trước của mặt ngửa đạt
đỉnh, và hai con số tương ứng cho mặt sấp. Bốn thống kê có **cùng
phân phối biên** (Sparre Andersen), nhưng so từng cặp thì chúng thắng
nhau theo chu trình, còn hai cặp chéo hoà đúng tuyệt đối. Tái dựng
tường minh từ abstract của
[arXiv:2612.36888](https://arxiv.org/abs/2612.36888)
(*The arcsine laws play rock-paper-scissors*, Jose Storopoli, nộp
22/12/2026).

> Chỉ đọc abstract: chứng minh có máy hỗ trợ cho mọi `n ≥ 3`, cận tích
> phân đường viền ngoài `n = 2500` và hai xác suất thắng giới hạn dạng
> tích phân kép `p1 ∈ (0,5573; 0,5591)`, `p2 ∈ (0,5464; 0,5479)` của
> tác giả **không** được tái lập ở đây. Lab tự dựng lại các đối tượng,
> kiểm chứng chính xác ở `n` nhỏ/trung bình và đo tốc độ tiến về giới
> hạn Brown mà abstract công bố.

## Mô hình

`S_k` = (#ngửa − #sấp) sau `k` lần tung, `S_0 = 0`.

- `A = #{k ∈ 1..n : S_k > 0}` — thời gian ngửa dẫn trước.
- `B` = `k ∈ 0..n` **đầu tiên** đạt `max S_k` — thời điểm đỉnh dẫn
  trước của ngửa (`B = 0` nếu ngửa không bao giờ dẫn).
- `C = #{k ∈ 1..n : S_k < 0}`, `D` = thời điểm đầu tiên đạt `min S_k`.
- `Z` = thời điểm 0 cuối cùng (`S_Z = 0`, lớn nhất).

Định nghĩa nghiêm ngặt (dẫn trước là `> 0`, đỉnh là lần **đầu tiên**
trên `0..n`) là chi tiết chịu lực: đổi sang đỉnh lần cuối hoặc dẫn
trước không nghiêm ngặt thì đẳng thức phân phối biên sụp (bảng 6),
trừ cặp đối ngẫu (không nghiêm ngặt + đỉnh lần cuối) cũng cho cùng
biên nhưng chu trình yếu hơn ở một cạnh.

## Cách tính chính xác

- **Liệt kê** toàn bộ `2^n` đường (oracle, `n ≤ 18`): phân phối chung,
  mọi cặp thắng/hoà/thua, mô-men, tương quan, điều kiện theo dấu `S_n`.
- **DP tăng dần** trạng thái `(S, max hiện tại, đếm dẫn trước, thời
  điểm đỉnh đầu tiên)` cho số đếm thắng/hoà/thua **chính xác** của
  A-vs-B và B-vs-C tại mọi `n ≤ 80` trong một lượt (đếm nguyên; trọng
  số float cho đồng xu lệch). Theo đối xứng ngửa/sấp, C-vs-D trùng
  A-vs-B và D-vs-A trùng B-vs-C.
- **DP `(S, A)`** cho phân phối biên chung tới `n = 200`, đối chiếu
  dạng đóng `n = 2N` chẵn: `P(X=0) = u_{2N}`,
  `P(X=j) = ½·u_{2⌊j/2⌋}·u_{2(N−⌊j/2⌋)}` với `j ≥ 1`,
  `u_{2m} = C(2m,m)/4^m`.
- **Phân rã cầu/excursion tại điểm 0 cuối** cho P(Z>A) chính xác tới
  `n = 200`.
- **Monte Carlo có seed** ở `n = 2500` cho chế độ giới hạn Brown.
- Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Phát hiện chính (benchmark 8 bảng)

- **Biên trùng tuyệt đối, chéo hoà tuyệt đối**: phân phối của
  A = B = C = D khớp từng giá trị tại mọi `n ≤ 18` liệt kê; dạng đóng
  `n` chẵn khớp DP/liệt kê, có cặp `P(X=2k) = P(X=2k+1)` (`k ≥ 1`) và
  `P(X=0) = 2·P(X=1)`. Kỳ vọng `E[X] = (n − E[#thời điểm 0])/2 < n/2`
  (n=18: 7,738 so 9) vì thời điểm hoà không tính cho phía nào. Cặp
  chéo A-vs-C và B-vs-D hoà đúng (thắng = thua từng phân số; B-vs-D
  thậm chí không bao giờ hoà khi `n ≥ 1`).
- **Chu trình và sàn 1/16 chặt tuyệt đối**: margin thắng−thua của cả
  hai loại cặp chu trình (A>B, B>C) đạt cực tiểu đúng `1/16 = 0,0625`
  tại `n = 4` (A>B còn tại `n = 5`) trên toàn miền đo chính xác
  `n = 3..80` — sàn `1/16` trong abstract là chặt, không phải ước
  lượng lỏng. Margin tăng dần về giới hạn: A>B 0,0972 và B>C 0,0988
  tại `n = 80`; `n < 3` không có chu trình (margin 0).
- **Hai cạnh chu trình hội tụ khác hẳn nhau**: hoà A=B còn rất lớn,
  `P(hoà)·√n ≈ 1,19` (hoà 0,133 tại `n = 80`), trong khi hoà B=C
  suy giảm như `≈ 0,34/n` (0,0043 tại `n = 80`). Hệ quả: P(B>C) đã
  bằng 0,5473 tại `n = 80` — nằm trong khoảng `p2` của tác giả —
  còn P(A>B) mới 0,4823 và phải ngoại suy `p1 + c/√n` (fit
  `n = 30..80` cho `p1 ≈ 0,5575`, `c ≈ −0,67`, **nằm trong khoảng
  (0,5573; 0,5591)** của abstract); fit ngây thơ cùng dạng cho B>C
  vượt khoảng `p2` (0,5514) vì hiệu chỉnh của nó không phải
  `1/√n`. Monte Carlo `n = 2500`: A>B 0,5437 (hoà 0,0208),
  B>C 0,5428.
- **Điểm 0 cuối thắng cả hai**: P(Z>A) chính xác tăng
  0,5000 → 0,6030 → 0,6624 tại `n = 4/16/200` tiến về
  `1 − 1/π = 0,6817`; P(Z>B) liệt kê 0,5519 tại `n = 18`, Monte
  Carlo 0,6082 tại `n = 2500` tiến về `2 − 2ln2 = 0,6137` (hai giới
  hạn abstract công bố). Z có biên khác hẳn: chỉ nhận giá trị chẵn,
  `P(Z=0) = P(Z=n) = u_n`, `E[Z] = ⌊n/2⌋`.
- **Tương quan giải thích chu trình**: tại `n = 16`,
  corr(A,B) = +0,641 nhưng corr(A,C) = −0,947 (A+C = n − #0 nên gần
  như đối nghịch hoàn hảo), corr(B,D) = −0,619, corr(A,D) = −0,673.
  Cùng biên nhưng tương quan khác nhau theo cặp là toàn bộ cơ chế.
  Điều kiện hoá theo dấu cuối: `S_n > 0` thì B>C margin 0,970 nhưng
  A>B chỉ 0,047; `S_n < 0` thì B>C đảo −0,811 trong khi A>B **vẫn**
  dương 0,084 (hoà 0,575) — cạnh A>B bền nhất trong chu trình.
- **Định nghĩa là chi tiết chịu lực** (`n = 12`): đỉnh lần cuối phá
  biên và đảo cạnh A>B thành −0,298; dẫn không nghiêm ngặt + đỉnh đầu
  cho margin A>B +0,499 nhưng B>C −0,089; cặp đối ngẫu (không nghiêm
  ngặt + đỉnh lần cuối) khôi phục biên trùng và chu trình với margin
  +0,084/+0,064.
- **Đồng xu lệch phá chu trình thành thứ bậc**: với xác suất ngửa
  `p = 0,6`, `n = 16`, mọi margin từng cặp xếp thành thứ tự truyền
  ứng A > B > C > D (A thắng tất cả, margin A>B +0,054, B>C +0,622,
  C>D +0,080). Margin A>B dương ở mọi `p` quét (0,3–0,75, `n = 48`),
  cực đại gần `p = 0,4` (0,096) và sụp về ~0 khi `p → 0,75`
  (0,0002, hoà tăng lại 0,290) — chu trình chỉ tồn tại đúng tại
  `p = 1/2`, lệch phía nào cũng có một "vua" truyền ứng.
- **Giới hạn arcsine bị nguyên tử tại 0 chi phối**: khoảng cách KS
  giữa CDF của `A/n` và luật arcsine bằng đúng `P(A=0)` tại mọi `n`
  đo (25–200), `KS·√n → √(2/π) = 0,798` — hội tụ chậm `1/√n` là do
  khối lượng tại biên, không phải do thân phân phối.

## Chạy

```bash
python3 -m unittest discover -s tests   # 24 test đối chiếu oracle
python3 -m benchmarks.bench             # 8 bảng benchmark (~55 giây)
```

## English summary

Exact small-scale laboratory for the arcsine rock-paper-scissors
cycle, rebuilt explicitly from the abstract of arXiv:2612.36888.
Four statistics of a fair coin walk (time heads lead, first peak time
of the heads lead, and the tails counterparts) share one marginal
distribution yet beat each other in a cycle, with exactly fair
diagonals. Enumeration, an incremental (position, running max, lead
count, first peak time) DP giving exact win/tie/lose counts to n=80,
a bridge/excursion decomposition for the last zero to n=200, a closed
form for the common marginal at even n, biased-coin float DP, and
seeded Monte Carlo at n=2500 measure the cycle margins (minimum
exactly 1/16 at n=4), the very different tie decays of the two cycle
edges, extrapolation to the Brownian limits quoted in the abstract,
definition sensitivity, and how any coin bias collapses the cycle
into a transitive hierarchy. Standard library only.

## Giấy phép

MIT — xem `LICENSE`.
