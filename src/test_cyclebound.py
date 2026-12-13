import sys; sys.path.insert(0, "src")
from fractions import Fraction
from cyclebound import *

def cycle_from(d, m):
    xs, x = [], m
    while True:
        xs.append(x); x = x//2 if x % 2 == 0 else 3*x + d
        if x == m: return xs

bad = undecided = tight = 0
for line in open("results/cycles_3xd.txt"):
    d, M, k, l = map(int, line.split())
    xs = cycle_from(d, M)
    odd = [x for x in xs if x % 2]
    assert len(odd) == k and len(xs) - k == l and min(odd) == M
    prod = Fraction(1)
    for x in odd: prod *= Fraction(3*x + d, x)
    assert prod == 2**l, ("identity fails", d, M)
    assert 3**k < 2**l <= Fraction(3*M + d, M)**k
    p, q, _ = min_denominator(lambda p, q: cmp_alpha_exact(p, q),
                              lambda p, q: cmp_beta_exact(p, q, d, M))
    if k < q: bad += 1; print("COUNTEREXAMPLE", d, M, k, l, q)
    # 交叉檢查區間算術版本
    A, B = make_iv_cmps(d, M, dps=60)
    try: assert min_denominator(A, B)[:2] == (p, q)
    except ArithmeticError: undecided += 1
    tight += (k == q)
print("checked", sum(1 for _ in open("results/cycles_3xd.txt")), "cycles; bad =", bad, "undecided(iv) =", undecided, "k == bound:", tight)
