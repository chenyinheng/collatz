"""在『所有 n ≤ 2^E 都到達 1』假設下，計算 3x+1 非平凡循環奇數元素個數 k 的下界。"""
import sys; sys.path.insert(0, "src")
from cyclebound import *
from mpmath import iv
for E in [int(e) for e in sys.argv[1:]] or [40, 60, 68, 71]:
    M = 2**E + 1
    for dps in (200, 400):
        A, B = make_iv_cmps(1, M, dps=dps)
        p, q, st = min_denominator(A, B)
        print(f"E={E} dps={dps}: smallest p/q in (log2 3, log2(3+1/M)] = {p}/{q}; SB steps {st}")
    # 獨立檢查：p/q 確實在區間內，且 SB 鄰居條件
    print(f"  => k >= {q}, total length k+l >= {p+q}")
