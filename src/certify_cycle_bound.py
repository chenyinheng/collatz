"""獨立驗證證書（不依賴 mpmath）：只用 Fraction 精確有理數算 ln 的上下界。
atanh(x) = Σ_{j≥0} x^{2j+1}/(2j+1)，0<x<1；前 J 項部分和 S_J 為下界，
尾項 ≤ x^{2J+1} / ((2J+1)(1-x^2))，故 S_J + 該值為上界。
ln2 = 2 atanh(1/3)；ln(3/2) = 2 atanh(1/5)；ln(1+1/(3M)) = 2 atanh(1/(6M+1))。
"""
import sys
from fractions import Fraction as F

def atanh_bounds(x, J):
    s = F(0); xp = x
    for j in range(J):
        s += xp / (2*j + 1); xp *= x*x
    return s, s + xp / ((2*J + 1) * (1 - x*x))      # xp = x^{2J+1}

def certify(E, L, R, J=60):
    M = 2**E + 1
    a2 = atanh_bounds(F(1, 3), J); a32 = atanh_bounds(F(1, 5), J)
    aM = atanh_bounds(F(1, 6*M + 1), 3)
    ln2 = (2*a2[0], 2*a2[1])
    ln3 = (ln2[0] + 2*a32[0], ln2[1] + 2*a32[1])
    lnb = (ln3[0] + 2*aM[0], ln3[1] + 2*aM[1])      # ln(3 + 1/M)
    print("ln2 width", float(ln2[1]-ln2[0]), " ln3 width", float(ln3[1]-ln3[0]))
    (p0, q0), (p1, q1) = L, R
    p, q = p0 + p1, q0 + q1
    checks = {
        "det p1*q0 - p0*q1 == 1": p1*q0 - p0*q1 == 1,
        "L < alpha : p0 ln2 < q0 ln3": p0*ln2[1] < q0*ln3[0],
        "alpha < m : q ln3 < p ln2": q*ln3[1] < p*ln2[0],
        "m < beta  : p ln2 < q ln(3+1/M)": p*ln2[1] < q*lnb[0],
        "beta < R  : q1 ln(3+1/M) < p1 ln2": q1*lnb[1] < p1*ln2[0],
        "q*(beta-alpha) < 1 (so p = ceil(q alpha))": q*(lnb[1] - ln3[0]) < ln2[0],
    }
    for k, v in checks.items(): print(f"  [{'OK' if v else 'FAIL'}] {k}")
    assert all(checks.values())
    print(f"CERTIFIED E={E}: L={p0}/{q0}, R={p1}/{q1}, mediant={p}/{q} => k >= {q}, l >= {p}")

if __name__ == "__main__":
    sys.path.insert(0, "src")
    from cyclebound import make_iv_cmps
    import cyclebound
    for E in (40, 68, 71):
        # 重跑 SB 下降並抓最後的 L、R
        A, B = make_iv_cmps(1, 2**E + 1, dps=300)
        p0, q0, p1, q1 = 1, 1, 1, 0
        while True:
            p, q = p0+p1, q0+q1
            if A(p, q) < 0: p0, q0 = p, q
            elif B(p, q) <= 0: break
            else: p1, q1 = p, q
        certify(E, (p0, q0), (p1, q1))
