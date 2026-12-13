"""Rigorous certificate for Result 25 (5x+1 backward-tree count). Kappa comes from the floating-point
iteration in fivex_tree_np; it is rationalized and then verified in mpmath interval arithmetic:
  (1) for every type t mod 5^k and every lift u (5 lifts mod 5^{k+1}):
      Σ_{a ≡ a0 (4), a ≥ a0, child live} κ_{type(child)} (5/2^a)^c / (1 − 2^{−cP}) ≥ κ_t;
  (2) max κ ≤ 1 − 16^{−c};
  (3) prints a lower bound for κ at the root type 19 mod 5^k.
Usage: python3 src/fivex_tree_certify.py k cnum/cden"""
import sys; sys.path.insert(0, "src")
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv
from fivex_tree_np import build, growth
k = int(sys.argv[1]); cnum, cden = map(int, sys.argv[2].split("/")); cf = cnum/cden
data = build(k); types, R, C, A, P = data; T = len(types)
lam, kap = growth(cf, data, 600); print(f"float growth {lam:.6f}", flush=True)
assert lam > 1
iv.dps = 30
c = iv.mpf(cnum)/cden
tmax = 1 - iv.mpf(16)**(-c)
D = 10**9
kq = [int(x * D) for x in kap]
s = Fr(int(float(tmax.a) * 10**9) - 1, 10**9) / Fr(max(kq), D)
sv = iv.mpf(s.numerator)/s.denominator
Kiv = [iv.mpf(x) / D * sv for x in kq]
assert (iv.mpf(max(kq)) / D * sv).b <= tmax.a
amax = int(A.max())
w = []; base = iv.mpf(5)**c; half = iv.mpf(2)**(-c); cur = iv.mpf(1)
for a in range(amax + 1):
    w.append(base * cur); cur = cur * half                  # w[a] = 5^c 2^{-ac}
geo = 1 / (1 - iv.mpf(2)**(-c*P))
sums = [iv.mpf(0)] * (5*T)
for r, cc, a in zip(R, C, A.astype(int)):
    sums[r] += Kiv[cc] * w[a]
worst = None
for row in range(5*T):
    m = sums[row]*geo - Kiv[row // 5]
    assert m.a > 0, ("FAIL", row, m)
    worst = m.a if worst is None or m.a < worst else worst
t19 = list(types).index(19 % 5**k)
print(f"CERTIFIED k={k} c={cnum}/{cden}: {T} types x 5 lifts, min margin {float(worst):.3e}; kappa(19) >= {float(Kiv[t19].a):.6f}")
