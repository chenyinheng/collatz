import sys; sys.path.insert(0, "src")
from residue_descent import S_count, B_bound
from fractions import Fraction as F
K = 1000
sc = S_count(K)
for k in (10, 20, 30, 40, 50, 60, 100, 200, 300, 500, 1000):
    s = sc[k-1]
    print(f"k={k:5d} |S_k|={s if k<=100 else '%.6e' % s}  density={s/2**k:.6e}  B(k)={float(B_bound(k)):.4f}")
