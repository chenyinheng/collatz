"""循環下界的工具。
α = log2 3。對 3x+d 映射、最小奇數元素 ≥ M 的循環，有 α < ℓ/k ≤ log2(3 + d/M)。
min_denominator 用 Stern–Brocot 下降找出開區間 (α, β] 內分母最小的有理數。
比較用精確整數（exact=True）或 mpmath 區間算術（exact=False，無法判定時丟例外）。
"""
from fractions import Fraction
import mpmath
from mpmath import iv

def cmp_alpha_exact(p, q):          # sign(p/q - log2 3)
    a, b = 2**p, 3**q
    return (a > b) - (a < b)

def cmp_beta_exact(p, q, d, M):     # sign(p/q - log2(3+d/M)) ⇔ 2^p M^q vs (3M+d)^q
    a, b = 2**p * M**q, (3*M + d)**q
    return (a > b) - (a < b)

def make_iv_cmps(d, M, dps=400):
    iv.dps = dps
    alpha = iv.log(iv.mpf(3)) / iv.log(iv.mpf(2))
    beta = iv.log(iv.mpf(3) + iv.mpf(d) / iv.mpf(M)) / iv.log(iv.mpf(2))
    def cmp(x, p, q):
        r = iv.mpf(p) / iv.mpf(q) - x
        if r.a > 0: return 1
        if r.b < 0: return -1
        raise ArithmeticError(f"cannot decide {p}/{q} at dps={dps}")
    return (lambda p, q: cmp(alpha, p, q)), (lambda p, q: cmp(beta, p, q))

def min_denominator(cmpA, cmpB):
    """回傳 (p,q,steps)：(α,β] 內分母最小的有理數 p/q。假設 1 < α < β（R 從 1/0 = ∞ 開始）。"""
    assert cmpA(1, 1) < 0
    p0, q0, p1, q1 = 1, 1, 1, 0      # L = p0/q0 < α,  β < R = p1/q1,  p1 q0 - p0 q1 = 1
    steps = 0
    while True:
        steps += 1
        p, q = p0 + p1, q0 + q1
        a = cmpA(p, q)
        assert a != 0                 # α 無理
        if a < 0:
            p0, q0 = p, q
        elif cmpB(p, q) <= 0:
            return p, q, steps
        else:
            p1, q1 = p, q
