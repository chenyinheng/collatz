"""5x+1：S5_k = {長度 k 的 parity vector，對所有 j ≤ k 有 5^{a_j} > 2^j}。精確 |S5_k|/2^k（DP）與 Lundberg 下界。"""
import math
from fractions import Fraction
L5 = math.log2(5)
def S5_ratio(K):
    cnt = {0: 1}; out = []
    for j in range(1, K + 1):
        new = {}
        for a, c in cnt.items():
            for b in (0, 1):
                a2 = a + b
                if 5**a2 > 2**j: new[a2] = new.get(a2, 0) + c
        cnt = new; out.append(Fraction(sum(cnt.values()), 2**j))
    return out
# θ：½(e^{−θ(L5−1)} + e^{θ}) = 1，θ > 0
f = lambda t: 0.5*(math.exp(-t*(L5-1)) + math.exp(t)) - 1
lo, hi = 1e-6, 2.0
for _ in range(200):
    mid = (lo+hi)/2
    (lo, hi) = (lo, mid) if f(mid) > 0 else (mid, hi)
theta = lo
bound = 0.5*(1 - math.exp(-theta*(L5-1)))
print(f"theta = {theta:.6f}, lower bound delta >= {bound:.6f}")
r = S5_ratio(1500)
for k in (1, 2, 5, 10, 50, 100, 500, 1000, 1500):
    print(f"k={k}: |S5_k|/2^k = {float(r[k-1]):.6f}")
    assert float(r[k-1]) >= bound

# ---- 嚴格檢查：θ = 6/25 時 E[e^{-θX}] ≤ 1，並給出嚴格下界 ----
from mpmath import iv
iv.dps = 50
th = iv.mpf(6)/25
x0 = iv.log(iv.mpf(5))/iv.log(iv.mpf(2)) - 1
EX = (iv.exp(-th*x0) + iv.exp(th))/2
print("E[e^{-θX}] in", EX)
assert EX.b < 1
lb = (1 - iv.exp(-th*x0))/2
print("rigorous bound (θ=6/25):", lb)
assert lb.a > 0.1359

# ---- 直接暴力驗證：σ(n) > k 對 S5_k 的類成立；且 {n ≤ N : σ>k} 的比例 ----
def U(x): return x//2 if x % 2 == 0 else (5*x+1)//2
def sigma_gt(n, k):
    x = n
    for j in range(1, k+1):
        x = U(x)
        if x < n: return False
    return True
def parity_in_S5(n, k):
    a, x = 0, n
    for j in range(1, k+1):
        a += x & 1; x = U(x)
        if 5**a <= 2**j: return False
    return True
for k in (1, 3, 8, 12, 16):
    N = 2**k * 8
    cnt_s = sum(1 for n in range(1, N+1) if parity_in_S5(n, k))
    for n in range(1, N+1):
        if parity_in_S5(n, k): assert sigma_gt(n, k), (n, k)
    cnt_sig = sum(1 for n in range(1, N+1) if sigma_gt(n, k))
    print(f"k={k}: N={N}, frac in S5_k={cnt_s/N:.6f} (DP {float(r[k-1]):.6f}), frac sigma>k={cnt_sig/N:.6f}")
    assert cnt_s == N // 2**k * int(r[k-1]*2**k)
    assert cnt_sig >= cnt_s
print("ALL OK")
