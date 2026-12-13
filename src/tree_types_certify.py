"""嚴格證書：k = 4、c = 0.44。用浮點迭代得到 κ，取有理近似並縮放，再用 mpmath 區間算術驗證
對每個型別 t、每個提升 u：Σ_{a 一週期} κ_{child}(3/2^a)^c / (1 − 2^{−c·per}) ≥ κ_t，且 max κ ≤ 1 − 4^{−c}。"""
import sys; sys.path.insert(0, "src")
from fractions import Fraction as Fr
from mpmath import iv
from tree_types import build, growth
k = int(sys.argv[1]); cnum, cden = map(int, sys.argv[2].split("/"))
cf = cnum / cden
lam, kap = growth(cf, k, 400)
print(f"float growth at c={cf}: {lam:.6f}")
types, idx, table, per = build(k)
iv.dps = 40
c = iv.mpf(cnum) / cden
target_max = 1 - iv.mpf(4)**(-c)
# 有理化：κ_t = floor(kap_t * 10^6)/10^6 * s，s 使 max ≤ target_max 的下界
kq = [Fr(int(x * 10**6), 10**6) for x in kap]
s = Fr(int(float(target_max.a) * 10**6) - 1, 10**6) / max(kq)
kq = [x * s for x in kq]
assert iv.mpf(max(kq).numerator) / max(kq).denominator <= target_max.a
K = [iv.mpf(x.numerator) / x.denominator for x in kq]
geo = 1 / (1 - iv.mpf(2)**(-c * per))
worst = None
for t in types:
    for lst in table[t]:
        ssum = iv.mpf(0)
        for a, ci in lst:
            if ci is not None: ssum += K[ci] * (iv.mpf(3) / iv.mpf(2)**a)**c
        ssum *= geo
        margin = ssum - K[idx[t]]
        assert margin.a > 0, (t, margin)
        worst = margin.a if worst is None or margin.a < worst else worst
print(f"CERTIFIED k={k} c={cnum}/{cden}: all {len(types)} types x 3 lifts satisfy F(kappa) >= kappa (min margin {float(worst):.3e});")
print(f"max kappa = {float(max(kq)):.6f} <= 1-4^-c = {float(target_max.a):.6f}; kappa(5 mod 3^k) = {float(kq[idx[5 % 3**k]]):.6f}")
