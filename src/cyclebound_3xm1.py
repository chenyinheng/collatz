"""3x−1 循環下界：循環的奇數元素 x ≥ M 時 (3 − 1/M)^k ≤ 2^ℓ < 3^k，即 ℓ/k ∈ [γ, α)，γ = log2(3 − 1/M)。
找 [γ, α) 中分母最小的有理數，並輸出 Farey 鄰居證書，以 Fraction 的 atanh 上下界獨立驗證。"""
import sys; sys.path.insert(0, "src")
from fractions import Fraction as F
from mpmath import iv
from certify_cycle_bound import atanh_bounds
def search(M, dps=300):
    iv.dps = dps
    al = iv.log(iv.mpf(3))/iv.log(iv.mpf(2)); ga = iv.log(iv.mpf(3) - iv.mpf(1)/M)/iv.log(iv.mpf(2))
    def cmp(x, p, q):
        r = iv.mpf(p)/q - x
        if r.a > 0: return 1
        if r.b < 0: return -1
        raise ArithmeticError
    p0, q0, p1, q1 = 0, 1, 1, 0        # L = 0/1 < γ, R = ∞（1·1 − 0·0 = 1）
    while True:
        p, q = p0+p1, q0+q1
        if cmp(ga, p, q) < 0: p0, q0 = p, q          # p/q < γ
        elif cmp(al, p, q) < 0: return (p0, q0), (p1, q1), (p, q)   # γ ≤ p/q < α
        else: p1, q1 = p, q                         # p/q ≥ α（α 無理故 >）
def certify(M, L, R, J=60):
    a2 = atanh_bounds(F(1,3), J); a32 = atanh_bounds(F(1,5), J)
    # ln(3 − 1/M) = ln3 + ln(1 − 1/(3M)) = ln3 − 2 atanh(1/(6M−1))   [(1−y)/(1+y) = 1 − 1/(3M) ⇔ y = 1/(6M−1)]
    aM = atanh_bounds(F(1, 6*M - 1), 3)
    ln2 = (2*a2[0], 2*a2[1]); ln3 = (ln2[0]+2*a32[0], ln2[1]+2*a32[1])
    lng = (ln3[0] - 2*aM[1], ln3[1] - 2*aM[0])
    (p0,q0),(p1,q1) = L, R; p, q = p0+p1, q0+q1
    ok = {
      "det": p1*q0 - p0*q1 == 1,
      "L < gamma: p0 ln2 < q0 ln(3-1/M)": p0*ln2[1] < q0*lng[0],
      "gamma < m: q ln(3-1/M) < p ln2": q*lng[1] < p*ln2[0],
      "m < alpha: p ln2 < q ln3": p*ln2[1] < q*ln3[0],
      "alpha < R: q1 ln3 < p1 ln2": q1*ln3[1] < p1*ln2[0],
      "q(alpha-gamma) < 1 (so p = ceil(q gamma))": q*(ln3[1]-lng[0]) < ln2[0],
    }
    for k_, v in ok.items(): print(f"  [{'OK' if v else 'FAIL'}] {k_}")
    assert all(ok.values()); return p, q
if __name__ == "__main__":
    # 測試：三個已知循環的 (ℓ, k)：(1,1), (3,2), (11,7)；用 M = 該循環最小奇元素，最小分母應 ≤ k
    for (l, k, M) in [(1,1,1), (3,2,5), (11,7,17)]:
        try:
            L, R, m = search(M); print(f"known cycle M={M}: (l,k)=({l},{k}), min denominator in [gamma,alpha) = {m}")
            assert m[1] <= k
        except ArithmeticError: print("undecidable (gamma rational?)", M)
    for E in map(int, sys.argv[1:]):
        M = 2**E + 1; L, R, m = search(M)
        print(f"E={E}: L={L} R={R} mediant={m}"); p, q = certify(M, L, R)
        print(f"CERTIFIED 3x-1 E={E}: any cycle with min odd element > 2^{E} has k >= {q}, l >= {p}")
