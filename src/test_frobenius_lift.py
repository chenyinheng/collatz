import sys; sys.path.insert(0, "src")
from poly_fp_general import mul, deg
def Tp(p): return lambda f: f >> 1 if f & 1 == 0 else mul(p, f) ^ 1
def sq(f): return mul(f, f)
# 引理：T_{p²}(f²) = T_p(f)²（f 奇）；T_{p²}²(f²) = T_p(f)²（f 偶）
for p in [0b11, 0b101, 0b111, 0b1011, 0b1101, 0b10011]:
    P2 = sq(p); A, B = Tp(p), Tp(P2)
    for f in range(1, 1 << 11):
        if f & 1: assert B(sq(f)) == sq(A(f))
        else:
            assert B(sq(f)) & 1 == 0 and B(B(sq(f))) == sq(A(f))
print("Frobenius lift lemma OK")
# 推論：p = x^{2^j}+1，起點 (x³+1)^{2^{j-1}} 的軌道次數增長
for j in (1, 2, 3):
    p = (1 << (2**j)) | 1; f = 0b1001
    for _ in range(j - 1): f = sq(f)
    T = Tp(p); mx = 0
    for s in range(20000): f = T(f); mx = max(mx, deg(f))
    print(f"p=x^{2**j}+1: max degree in 20000 steps = {mx}")
