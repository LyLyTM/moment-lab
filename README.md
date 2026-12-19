# moment-lab

Mô phỏng chính xác ở quy mô nhỏ bài toán **tổng moment bậc hai và bậc ba của tập con trên trường hữu hạn** — liệt kê toàn bộ tập con làm oracle, không xấp xỉ.

Bài báo tham chiếu: Qi Liu, Xuefei Wu, Haiyan Zhou, *The second and third moment subset sums over finite fields with applications to coding theory*, arXiv:2612.28788 (nộp 17/12/2026).

## Bài toán

Với tập con `I` gồm `k` phần tử của `F_q`, tổng lũy thừa bậc `j` là `p_j(I) = sum_{x in I} x^j`. Ký hiệu `N_k(F_q, b, m)` là số tập con `k` phần tử có `m` tổng lũy thừa đầu tiên bằng vectơ đích `b`. Bài báo chứng minh, khi đặc số ít nhất 5:

- `m = 2`: `q >= 13` và `4 <= k <= q-4` thì **mọi** cặp đích đều đạt được;
- `m = 3`: `q >= 19` và `6 <= k <= q-6` thì **mọi** bộ ba đích đều đạt được;

và cả hai ngưỡng đều sắc nói chung (Remark 3.3 và 4.4). Ứng dụng: loại trừ deep hole dạng chỉ định cho mã Reed–Solomon xoắn (twisted RS/GRS), mã twisted GRS almost MDS, mã Roth–Lempel tổng quát không MDS.

## Cài đặt ở đây

- Liệt kê chính xác mọi tập con `k` phần tử trên trường nguyên tố `F_p` và trên `GF(25)` (ca sàng riêng của bài báo), dựng bản đồ moment đầy đủ `b -> N_k(F_q, b, m)`.
- Phân loại đích theo nhóm affine `x -> a x + t`: với `m = 2` bất biến là dấu Legendre của `D = k p2 - p1^2`; với `m = 3` là cặp `(J = c3^2/c2^3, eta(c2))` của moment đã tâm hoá (và lớp của `c3` modulo lập phương khi `c2 = 0`).
- Dạng xây dựng 6 phần tử của Lemma 4.1 (`{-lam ± s1, ±s2, lam ± s3}` sau khi tâm hoá), tìm kiếm chính xác mọi `lam, u`.
- Đồng nhất thức Newton giữa tổng lũy thừa và hàm đối xứng sơ cấp; hằng số sàng `D_k` của ca `q = 25`; kiểm tra deep hole của mã RS nhỏ bằng nội suy mọi tập vị trí.

Thư viện chuẩn Python thuần, không phụ thuộc ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 benchmarks/bench_moment.py
```

## Phát hiện chính (liệt kê chính xác)

- **Tái lập tuyệt đối các ví dụ sắc của bài báo**: `N_4(F_11,(0,0),2) = 0`, `N_3(F_17,(0,0),2) = N_14(F_17,(0,0),2) = 0` (vì `-3` không là chính phương mod 17), `N_6(F_17,(0,0,0),3) = 0`, `N_5(F_19,(0,0,0),3) = N_14(F_19,(0,0,0),3) = 0`; ca liệt kê `q = 13, k = 4,5,6` cho đủ 169 cặp; bảng hằng số `D_k` và biên `C(25,k) - 624 D_k` khớp từng số với bài báo.
- **Đích thiếu ở biên luôn là đúng một lớp affine**: tại `(q,k,m) = (11,4,2), (17,3,2), (23,3,2)` các đích thiếu là chính xác `q` đích có `D = 0`; tại `(17,6,3)` và `(23,5,3)` là chính xác `q` đích có moment tâm hoá `(c2,c3) = (0,0)` — phủ 99,65% tại `q=17, k=6, m=3`, chỉ thiếu một quỹ đạo tịnh tiến duy nhất.
- **Số đếm chỉ phụ thuộc lớp affine**: mọi lớp bất biến có đúng một giá trị `N` (kiểm chứng `m=2` tại 4 ca, `m=3` tại 4 ca gồm cả ca thiếu đích). Toàn bộ bản đồ moment `q^m` đích nén xuống 3 lớp (`m=2`) hoặc khoảng `q + O(1)` lớp (`m=3`: 24 lớp tại `q=19, k=6`).
- **Ngưỡng định lý đủ nhưng không cần theo từng `q`**: phủ đầy đủ đã đạt tại `k=3` cho `m=2` khi `q = 13, 19, 31` (nhưng không tại `q = 17, 23, 29` — đúng các `q` mà `-3` không là chính phương), và tại `k=5` cho `m=3` khi `q = 29, 31`; ngược lại `q=17, m=3` phải tới `k=8` mới phủ đầy đủ.
- **Dạng xây dựng Lemma 4.1 mạnh hơn chứng minh nhiều**: chứng minh cần `q >= 179`, nhưng tìm kiếm chính xác trên dạng `{-lam ± s1, ±s2, lam ± s3}` đã thành công cho **mọi** đích từ `q = 23` (12.167/12.167), và 99,65% tại `q=17`, 95,01% tại `q=19` — phần thiếu tại `q=19` là giới hạn của dạng xây dựng, không phải của bài toán (định lý bảo đảm phủ đầy đủ).
- **GF(25) phủ đầy đủ sớm**: `m=2` đã phủ đủ 625 cặp ngay tại `k=3` (min count 3), `k=4` min 14.
- **`m=4` chưa theo mẫu `2m` ở quy mô này**: `q=23, k=8` mới phủ 89,05% (thiếu 30.636/279.841), `q=29, k=7` phủ 88,86% — trung bình số tập con trên mỗi đích còn dưới 2, nên đây là giới hạn đếm chứ chưa nói được về ngưỡng thật.
- **Deep hole RS**: từ `x^k` cách mã `RS_k(F_13)` đúng `q-k` (bán kính phủ) với `k = 4,5,6`, còn `x^(k+1)` chỉ cách `q-k-1` — dạng chuẩn là deep hole, dạng bậc cao hơn thì không.

## English summary

Exact small-scale enumeration of second/third moment subset sums over finite fields (arXiv:2612.28788). Full moment maps `b -> N_k(F_q, b, m)` over prime fields and GF(25), affine-orbit classification of targets (Legendre class of `D = k p2 - p1^2` for m=2; `(J, eta(c2))` for m=3), the Lemma 4.1 constructive 6-subset form, Newton identities, the q=25 sieve constants, and a Reed–Solomon deep-hole check. Findings: the paper's sharpness witnesses and q=13/q=25 numbers reproduce exactly; missing targets at the boundary form a single affine orbit; counts depend only on the affine invariant; the constructive form already succeeds for every target at q=23 although the proof needs q>=179. Pure Python standard library; 20 unit tests, 15 benchmark tables.
