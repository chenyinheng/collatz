"""模 2^k 下降類的工具與測試。Terras 映射 U(x) = x/2（偶）、(3x+1)/2（奇）。
U^j(n) = (3^{a_j} n + c_j) / 2^j，c_0 = 0，c_{i+1} = 3^{b_i} c_i + b_i 2^i。"""
import sys
from fractions import Fraction as F

def parity_vec(n, k):
    v = []
    for _ in range(k):
        b = n & 1; v.append(b); n = (3*n + 1)//2 if b else n//2
    return tuple(v)

def first_descent(v):
    """回傳第一個 j（1..len v）使 3^{a_j} < 2^j，以及 (a_j, c_j)；沒有則 None。"""
    a = c = 0
    for i, b in enumerate(v):
        if b: c = 3*c + 2**i; a += 1
        j = i + 1
        if 3**a < 2**j: return j, a, c
    return None

def in_S(v): return first_descent(v) is None

def S_count(k):
    """DP：長度 k 且所有 j ≤ k 都 3^{a_j} > 2^j 的 0/1 向量個數。"""
    cnt = {0: 1}
    out = []
    for j in range(1, k + 1):
        new = {}
        for a, c in cnt.items():
            for b in (0, 1):
                a2 = a + b
                if 3**a2 > 2**j: new[a2] = new.get(a2, 0) + c
        cnt = new; out.append(sum(cnt.values()))
    return out

def B_bound(k):
    """B(k) = max_{j≤k} (a/2)/(1 - 3^a/2^j)，a = 最大的使 3^a < 2^j 的整數。"""
    best = F(0)
    for j in range(1, k + 1):
        a = 0
        while 3**(a + 1) < 2**j: a += 1
        best = max(best, F(a, 2) / (1 - F(3**a, 2**j)))
    return best

if __name__ == "__main__":
    # 測試 1：parity vector 是 Z/2^k → {0,1}^k 的雙射
    for k in range(1, 17):
        assert len({parity_vec(r, k) for r in range(2**k)}) == 2**k
        assert all(parity_vec(r, k) == parity_vec(r + 2**k * 7, k) for r in range(0, 2**k, 37))
    print("test1 bijection k<=16 OK")
    # 測試 2：公式 U^j(n) = (3^a n + c)/2^j，以及 c_j/2^j < a_j/2（第一次下降時），最後一步是偶數步
    for n in range(1, 200000):
        v = parity_vec(n, 30); fd = first_descent(v)
        if fd:
            j, a, c = fd
            x = n
            for _ in range(j): x = (3*x + 1)//2 if x & 1 else x//2
            assert x * 2**j == 3**a * n + c
            assert F(c, 2**j) < F(a, 2) or a == 0
            if j >= 2: assert v[j - 1] == 0
            if n > F(c, 2**j - 3**a): assert x < n
    print("test2 formula / c-bound / last-step-even OK")
    # 測試 3：|S_k| 的 DP 與暴力一致，且 ≤ (2+√3)^{k/2}（比較平方：|S_k|^2 ≤ (2+√3)^k）
    sc = S_count(20)
    for k in range(1, 21):
        brute = sum(1 for r in range(2**k) if in_S(parity_vec(r, k)))
        assert brute == sc[k - 1], (k, brute, sc[k - 1])
    import mpmath; mpmath.mp.dps = 50
    for k, s in enumerate(S_count(400), 1):
        assert s * s <= (2 + mpmath.sqrt(3))**k
    print("test3 S_k DP = brute (k<=20), Chernoff bound holds k<=400 OK")
    # 測試 4：n > B(k) 且不在 S_k 的 n 在 k 步內嚴格下降
    for k in (5, 10, 20):
        B = B_bound(k)
        for n in range(2, 300000):
            v = parity_vec(n, k)
            if not in_S(v) and n > B:
                j = first_descent(v)[0]; x = n
                for _ in range(j): x = (3*x + 1)//2 if x & 1 else x//2
                assert x < n
        print(f"test4 k={k} B={float(B):.3f} OK")
