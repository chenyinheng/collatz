"""測試 2-adic 共軛的有限版本與週期點公式。"""
from fractions import Fraction as F
import random
def U_mod(x, K):      # 在 Z/2^K 上無法定義 U；改用整數代表元計算前 K 個 parity
    v = []
    for _ in range(K):
        b = x & 1; v.append(b); x = (3*x + 1)//2 if b else x//2
    return v
def Q_mod(x, K): return sum(b << i for i, b in enumerate(U_mod(x, K)))
random.seed(3)
# (1) 等距：v2(Q(x) − Q(y)) = v2(x − y)（截到 K 位）
K = 40
for _ in range(20000):
    x = random.getrandbits(60); y = x ^ (random.getrandbits(60) << random.randrange(0, 45))
    if x == y: continue
    d = (x - y) & -(x - y); v = d.bit_length() - 1
    qd = (Q_mod(x, K) - Q_mod(y, K)) % 2**K
    vq = (qd & -qd).bit_length() - 1 if qd else K
    assert vq == min(v, K), (x, y, v, vq)
print("isometry v2(Q(x)-Q(y)) = v2(x-y) OK")
# (2) 共軛：Q(U(x)) 的前 K−1 位 = Q(x) 右移一位
for _ in range(5000):
    x = random.getrandbits(60); ux = (3*x + 1)//2 if x & 1 else x//2
    assert Q_mod(ux, K - 1) == Q_mod(x, K) >> 1
print("conjugacy Q∘U = shift∘Q OK")
# (3) 週期點：對每個長度 L ≤ 10 的字 w，x_w = c(w)/(2^L − 3^a) 的 2-adic 展開的 parity 序列為 w 的週期重複
def c_of(w):
    a = c = 0
    for i, b in enumerate(w):
        if b: c = 3*c + 2**i; a += 1
    return a, c
def parity_of_rational(r, n):   # r 為分母奇數的有理數，回傳前 n 個 U-parity
    out = []
    for _ in range(n):
        b = (r.numerator * pow(r.denominator, -1, 2)) % 2 if r.denominator % 2 else None
        b = r.numerator % 2  # 分母奇時 r ≡ numerator (mod 2)
        out.append(b); r = (3*r + 1)/2 if b else r/2
    return out
cnt = 0; integer_cycles = set()
for L in range(1, 11):
    for m in range(2**L):
        w = [(m >> i) & 1 for i in range(L)]
        a, c = c_of(w)
        x = F(c, 2**L - 3**a)
        assert x.denominator % 2 == 1
        assert parity_of_rational(x, 3*L) == w * 3, (w, x)
        cnt += 1
        if x.denominator == 1 and x > 0: integer_cycles.add(int(x))
print(f"periodic point formula OK for all {cnt} words of length <= 10; positive integer periodic points: {sorted(integer_cycles)}")
