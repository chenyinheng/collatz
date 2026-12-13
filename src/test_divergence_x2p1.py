"""驗證結果 7 證明中的每個中間封閉式（p = x²+1，k = 2^m）。多項式以整數位元表示。"""
import sys; sys.path.insert(0, "src")
from poly_fp_general import mul, deg
def T(f): return f >> 1 if f & 1 == 0 else mul(0b101, f) ^ 1
def pw(a, e):
    r = 1
    for _ in range(e): r = mul(r, a)
    return r
def divmod2(a, b):
    q = 0; db = deg(b)
    while a and deg(a) >= db:
        s = deg(a) - db; q ^= 1 << s; a ^= b << s
    return q, a
def exact_div(a, b):
    q, r = divmod2(a, b); assert r == 0; return q
X1, Q = 0b11, 0b111
F = lambda k: sum(1 << (3*i) for i in range(k + 1))
assert [T(F(1)) for _ in [0]] and (lambda f: [f := T(f) for _ in range(9)][-1])(F(1)) == F(2)
for m in range(1, 8):
    k = 2**m; f = F(k)
    f = T(f); assert f & 1 == 0; f = T(f); assert f & 1 == 0; f = T(f)       # "100"
    g = 1 ^ mul(1 << 1, mul(pw(X1, 2), pw(0b1001, k - 1)))                    # 1 + x(x+1)^2 P^{k-1}
    assert f == g
    h = f
    for j in range(0, 3*k + 2):
        br = mul(pw(X1, 2*j), 1 << (3*k + 1 - j)) ^ 0b10                     # (x+1)^{2j} x^{3k+1-j} + x
        w = exact_div(mul(X1, br), Q)
        assert h == 1 ^ w, (k, j)
        if j < 3*k + 1:
            assert h & 1 == 1
            h = T(h); assert h & 1 == 0; h = T(h)                              # "10"
    assert h & 1 == 0
    z = T(h)                                                                   # "0"
    lhs = mul(pw(X1, 2*k - 4), z ^ 1); rhs = mul(1 << (2*k - 4), F(2*k) ^ 1)
    assert lhs == rhs
    for j in range(k - 2):                                                     # "100"^{k-2}
        assert z & 1 == 1; z = T(z); assert z & 1 == 0; z = T(z); assert z & 1 == 0; z = T(z)
    assert z == F(2*k)
    print(f"k={k}: all closed forms and parities verified; T^(9k)(f_k) = f_(2k)")
