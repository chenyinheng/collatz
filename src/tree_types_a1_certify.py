"""結果 10‴ 的嚴格證書（含 a = 1 子節點）：用 tree_types_a1_np 的浮點迭代得 κ，有理化後以 mpmath 區間算術驗證
Σ(t,u) ≥ κ_t（所有型別、所有提升）與 max κ ≤ 1 − 4^{−c}。用法：python3 tree_types_certify_np.py k cnum/cden"""
import sys; sys.path.insert(0, "src")
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv
from tree_types_a1_np import build, growth
k = int(sys.argv[1]); cnum, cden = map(int, sys.argv[2].split("/")); cf = cnum/cden
data = build(k); types, idx, R, C, A, P = data; T = len(types)
lam, kap = growth(cf, data, 400); print(f"float growth {lam:.6f}", flush=True)
iv.dps = 30
c = iv.mpf(cnum)/cden
tmax = 1 - iv.mpf(4)**(-c)
D = 10**9
kq = [int(x * D) for x in kap]                         # κ'_t = kq_t / D（再整體縮放 s）
s = Fr(int(float(tmax.a) * 10**9) - 1, 10**9) / Fr(max(kq), D)
Kiv = [iv.mpf(x) / D * (iv.mpf(s.numerator) / s.denominator) for x in kq]
assert (iv.mpf(max(kq)) / D * (iv.mpf(s.numerator)/s.denominator)).b <= tmax.a
amax = int(A.max())
w = {}
base3 = iv.mpf(3)**c; half = iv.mpf(2)**(-c)
cur = iv.mpf(1)
for a in range(0, amax + 1):
    w[a] = base3 * cur; cur = cur * half                 # w[a] = 3^c 2^{-ac}
geo = 1 / (1 - iv.mpf(2)**(-c*P))
sums = [iv.mpf(0)] * (3*T)
order = np.argsort(R, kind="stable")
for r, cc, a in zip(R[order], C[order], A[order].astype(int)):
    sums[r] += Kiv[cc] * w[int(a)]
worst = None
for row in range(3*T):
    m = sums[row]*geo - Kiv[row // 3]
    assert m.a > 0, ("FAIL", row, m)
    worst = m.a if worst is None or m.a < worst else worst
t5 = int(idx[5 % 3**k])
print(f"CERTIFIED k={k} c={cnum}/{cden}: {T} types x 3 lifts, min margin {float(worst):.3e}; kappa(5) >= {float(Kiv[t5].a):.6f}")
