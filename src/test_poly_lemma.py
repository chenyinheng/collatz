import sys; sys.path.insert(0, "src")
from poly_f2 import T, deg
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pw(a, e):
    r = 1
    for _ in range(e): r = mul(r, a)
    return r
X1 = 0b11  # x+1
def U(f): return T(T(f)) if f & 1 else T(f)   # 奇數時 T 之後必為偶，再除 x
cnt = 0
for g in range(1, 1 << 12, 2):          # g(0) = 1
    for r in range(1, 12):
        f = 1 ^ (g << r)                # 1 + x^r g
        y = f
        for i in range(1, r + 1):
            assert y & 1, "應為奇"
            assert T(y) & 1 == 0, "T 奇數步後應被 x 整除"
            assert deg(T(y)) == deg(y) + 1
            y = U(y)
            assert y == 1 ^ mul(1 << (r - i), mul(pw(X1, i), g)), (g, r, i)
            assert deg(y) == deg(f)
        assert y & 1 == 0                # 1 + (x+1)^r g 被 x 整除
        cnt += 1
print("odd-run lemma OK on", cnt, "cases")
