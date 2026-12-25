# shallowcliff-lab — Độ sâu cổng hai qubit tối thiểu của Clifford và trạng thái stabilizer trên đường thẳng

Lab census exact (thư viện chuẩn Python, không phụ thuộc ngoài) cho câu hỏi:
trên một **đường thẳng qubit** (chỉ cổng hai qubit kề nhau), một toán tử
Clifford hay một trạng thái stabilizer cần **độ sâu cổng hai qubit** tối
thiểu bao nhiêu — khi cổng một qubit miễn phí — và con số đó so với các
cận tiệm cận đã công bố ra sao ở quy mô nhỏ đếm được toàn bộ?

Cảm hứng từ abstract arXiv:2612.39560 (Timothée Goubault de Brugière, Ali
Javadi-Abhari, Tristan Cam, Simon Martiel, nộp 23/12/2026): construction
Clifford độ sâu `6n` (`5n` nếu cho phép hoán vị qubit cuối), cải thiện mốc
`7n-4` trước đó; chuẩn bị trạng thái stabilizer độ sâu `n+ceil(n/2)+3`
(`n+3` nếu hoán vị), cải thiện mốc `2n-2`; số liệu ngẫu nhiên của tác giả
tiến về `5n` và `n+3`. Lab này **chỉ đọc abstract**: không tái lập
construction hay chứng minh của tác giả, mà tính **độ sâu tối thiểu exact
bằng BFS toàn bộ không gian** ở quy mô nhỏ, để thấy các cận tuyến tính kia
chùng đến đâu khi `n` nhỏ và cấu trúc ca khó nhất trông thế nào. Mọi con số
dưới đây do lab tự tính và tự kiểm chứng.

## Mô hình của lab

- **Clifford** modulo pha Pauli = ma trận symplectic trên `F_2` (tác động
  lên generator Pauli `X/Z`); tổng số `|Sp(2n,F_2)|`. Cổng một qubit
  (H, S) miễn phí; một lớp độ sâu 1 là một **matching** các cạnh kề. Vì
  cổng một qubit miễn phí, mọi cổng vướng víu trên một cạnh tương đương
  CZ modulo cổng một qubit (`CNOT = (I⊗H)·CZ·(I⊗H)`), và các cạnh trong
  matching rời nhau, nên một lớp được mô tả trọn bởi matching của nó.
  Khoảng cách tính bằng **0-1 BFS exact có relax đầy đủ** (cổng một qubit
  chi phí 0, lớp chi phí 1) — ghi nhận lần chạm đầu tiên là **sai** trong
  0-1 BFS, bản prototype đầu của lab đã mắc lỗi này và cho max phồng
  (8 thay vì 7 ở Clifford `n=3`, 6 thay vì 5 ở stabilizer `n=5`).
- **Trạng thái stabilizer** modulo dấu Pauli (Pauli là cổng một qubit
  miễn phí) = **không gian con Lagrangian** của vectơ Pauli `(x|z)` trong
  `F_2^{2n}`, mã hoá bằng dạng bậc thang rút gọn của một cơ sở; tổng số
  `prod_{k=1..n}(2^k+1)`. Độ sâu/số cổng chuẩn bị là khoảng cách BFS từ
  không gian con của `|0...0>`.
- **Count** = số cổng hai qubit (mỗi cổng một lớp); **depth** cho phép
  cổng rời nhau chung lớp. Trên đường thẳng `n<=3`, matching có tối đa một
  cạnh nên depth = count.

## Phát hiện chính (benchmark 10 bảng)

- **Cận tuyến tính của bài báo rất chùng ở quy mô census được.** Clifford
  `n=3`: độ sâu tối thiểu tối đa trên toàn bộ 1.451.520 toán tử là **7**
  (trung bình 4,2573; phân bố `{0:216, 1:3888, 2:33048, 3:181224,
  4:651240, 5:530712, 6:50976, 7:216}`), so cận `6n=18`, `5n=15`,
  `7n-4=17`. `n=2`: max **3**, trung bình đúng 1,5. Stabilizer: max depth
  `n=2..5` là **1, 3, 4, 5** — đúng bằng `n` tại `n=4,5` — so cận
  `n+ceil(n/2)+3` = 6, 8, 9, 11 và cận hoán vị `n+3` = 5, 6, 7, 8; max
  count tương ứng 1, 3, 5, **8**. Trung bình depth `n=5` là 3,3797 so
  trung bình count 5,2941: song song hoá tiết kiệm trung bình 1,91 lớp,
  tiết kiệm tối đa 3 lớp (10.044/75.735 trạng thái), và chỉ 2.835 trạng
  thái không tiết kiệm được lớp nào.
- **Ca khó nhất Clifford là duy nhất modulo cổng một qubit.** Tại `n=3`,
  đúng **216** toán tử đạt max 7 — bằng đúng cỡ quỹ đạo cổng một qubit
  trái `6^3` — và chúng tạo thành **một** lớp tương đương cổng-một-qubit-
  trái duy nhất (tổng số lớp như vậy là 6.720). Tại `n=2` cũng vậy: 36 ca
  khó nhất, một lớp. Phía stabilizer `n=5`: 3.456 trạng thái depth 5,
  trong đó 216 trạng thái đồng thời đạt max count 8.
- **Hoán vị qubit cuối giúp nhiều hơn hẳn ở quy mô nhỏ so với tỉ lệ
  `6n→5n` gợi ý.** Clifford `n=3`: max 7→**5**, trung bình
  4,2573→3,3563. Stabilizer `n=4`: max depth 4→**2**, và phân bố
  hoán-vị-cho-phép `{0:81, 1:432, 2:1782}` **trùng khớp từng số** với
  phân bố kiến trúc đầy đủ (all-to-all) — ở `n=4`, cho phép đổi tên qubit
  cuối mạnh ngang cho phép mọi cặp tương tác. Các trạng thái khó nhất
  `n=5` (depth 5) sau hoán vị tối ưu chỉ còn depth **1** (216 trạng thái)
  hoặc **2** (3.240 trạng thái): độ khó của chúng gần như toàn bộ là do
  thứ tự qubit trên đường thẳng không khớp cấu trúc vướng víu.
- **Kiến trúc:** một cạnh thêm (vòng = đầy đủ tại `n=3`) hạ max Clifford
  7→6, trung bình 4,2573→3,5094. Stabilizer `n=5`: max depth đường
  thẳng/vòng/đầy đủ = **5/4/3**, trung bình 3,3797/2,6196/2,0599; `n=4`:
  4/3/2. Đường thẳng phạt đúng khoảng 1 lớp max so vòng và 2 lớp so đầy
  đủ ở cả hai quy mô census được.
- **Họ đặc biệt rẻ bất ngờ:** cluster (graph state đường đi) depth **2**
  mọi `n>=3` (construction hai lớp CZ chẵn/lẻ, kiểm chứng mô phỏng tới
  `n=12`); GHZ depth exact `n=2..5` là 1, 2, 2, 3 và construction mở rộng
  khoảng nhiễm từ giữa đạt `ceil(n/2)` kiểm chứng tới `n=12` (cận dưới
  nón sáng `ceil((n-1)/2)`, khe tối đa 1). Graph state chu trình là họ đắt
  nhất trong các họ xét tại `n=5` (depth 4, count 6) vì cạnh đóng vòng
  `(4,0)` không kề trên đường thẳng; star và complete graph state đều
  depth 3 như GHZ tại `n=5`.
- **Routing:** CZ/CNOT giữa hai đầu `n=3` có khoảng cách exact **4** —
  bridge gate 4 CNOT là tối ưu, không chỉ là construction tiện; SWAP kề
  khoảng cách 3, SWAP hai đầu `n=3` khoảng cách **7** (rẻ hơn 9 cổng của
  ba SWAP kề nối tiếp). Tại `n=4`, CNOT hai đầu: construction bridge đệ
  quy 10 CNOT so 13 CNOT đường SWAP, cả hai kiểm chứng bằng ma trận
  symplectic.
- **Đếm mạch ngây thơ cho cận dưới gần như vô dụng:** số mạch depth `d`
  tối đa `6^{n(d+1)}·M^d` (M = số matching) bị lựa chọn cổng một qubit
  `6^n` mỗi lớp nuốt chửng — cận dưới đếm cho Clifford chỉ là
  1, 2, 2, 3, 4, 4, 5, 6, 6, 7, 7 tại `n=2..12` (so cận trên `6n`), và
  cho stabilizer chỉ 0 hoặc 1 tới tận `n=10`. Khoảng trống giữa cận đếm
  và cận construction là nơi toàn bộ nội dung của bài toán nằm; census
  exact cho thấy ở `n<=5` sự thật nằm sát phía dưới hơn nhiều so với cận
  trên tuyến tính.
- **Ablation:** chỉ-CZ và chỉ-CNOT cho khoảng cách **giống hệt từng trạng
  thái** (kiểm chứng census stabilizer `n=4` và Clifford `n=2`), đúng như
  lập luận tương đương modulo cổng một qubit. Nếu cổng một qubit H/S
  tính phí 1 như cổng hai qubit, Clifford `n=3` max nhảy 7→**23**, trung
  bình 4,2573→14,9349 — giả định "cổng một qubit miễn phí" chịu gần như
  toàn bộ độ nông. Đứt cạnh giữa tại stabilizer `n=5` chỉ còn
  2.025/75.735 = **2,67%** trạng thái tới được (đúng tích hai thành phần
  135×15); Clifford `n=3` còn một cạnh chỉ tới được 0,30% toán tử.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 10 bang
```

## Giới hạn và hướng tiếp

- Census exact dừng ở Clifford `n=3` (1,45 triệu) và stabilizer `n=5`
  (75.735 không gian con); `n=4` Clifford có 4,7e10 toán tử và stabilizer
  `n=6` có 4,92 triệu không gian con — BFS exact cần canonical hoá theo
  quỹ đạo cổng một qubit hoặc tìm kiếm hai chiều mới qua được.
- Mô hình bỏ qua pha Pauli/dấu stabilizer (hợp lệ vì Pauli miễn phí) và
  không tính chi phí cổng một qubit trừ ablation; độ sâu thật trên phần
  cứng còn phụ thuộc thời gian cổng một qubit và lỗi từng cạnh.
- Hướng tiếp: đọc toàn văn đối chiếu construction CNOT+CZ rewriting của
  tác giả và đo độ sâu construction đó trên instance ngẫu nhiên `n` lớn;
  census stabilizer `n=6` bằng BFS lớp tương đương cổng một qubit
  (graph state + local complementation); chứng minh max depth stabilizer
  bằng `n` cho `n` lớn hơn hoặc tìm phản ví dụ; Clifford `n=4` bằng
  meet-in-the-middle trên lớp tương đương hai phía.

## English summary

Exact small-n census of two-qubit gate depth on a line of qubits, inspired
by the abstract of arXiv:2612.39560 (depth `6n`/`5n` Clifford constructions,
`n+ceil(n/2)+3`/`n+3` stabilizer preparation; constructions not reproduced).
Cliffords are symplectic matrices over F_2 and stabilizer states are
Lagrangian subspaces modulo Pauli signs; single-qubit gates are free, a
depth layer is a matching of adjacent edges, and distances are exact 0-1
BFS. Findings: worst-case Clifford depth at `n=3` is 7 (mean 4.2573) versus
the `6n=18` bound, attained by a single left-local equivalence class of 216
operators; worst-case stabilizer preparation depth at `n=2..5` is 1, 3, 4, 5
versus bounds 6, 8, 9, 11. Final qubit permutation cuts the `n=3` Clifford
maximum 7→5 and the `n=4` stabilizer maximum 4→2, exactly matching the
all-to-all distribution there; the hardest `n=5` stabilizer states drop from
depth 5 to depth 1–2 after optimal permutation. Cluster states need depth
2, GHZ needs `ceil(n/2)` by an interval-expansion construction verified to
`n=12`, distance-2 CZ/CNOT costs exactly 4 (bridge gate optimal), and naive
circuit counting gives near-useless lower bounds because free locals swamp
the count. Pure standard library; 21 tests, 10 benchmark tables.
