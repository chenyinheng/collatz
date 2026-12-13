"""結果 10‴ 的測試：(1) 含 a = 1 的型別表（tree_types_a1_np.build）與實際子節點一致；
(2) a = 1 的子節點確實 < m 且其 T 軌道經 2m 到 m；(3) 實際活節點數 ≥ 證書下界 κ(5)(X/5)^c。"""
import sys; sys.path.insert(0, "src")
import numpy as np
from tree_types_a1_np import build
for k in (3, 5):
    M = 3**k
    types, idx, R, C, A, P = build(k)
    rows = {}
    for r, cc, a in zip(R, C, A.astype(int)):
        rows.setdefault(int(r), []).append((a, int(cc)))
    for m in range(5, 20000, 2):
        if m % 3 == 0: continue
        t = m % M; j = (m % (3*M) - t)//M; row = 3*int(idx[t]) + j
        a0 = 2 if m % 3 == 1 else 1
        actual = []
        for a in range(a0, a0 + P, 2):
            ch = (2**a * m - 1)//3
            assert (2**a*m - 1) % 3 == 0 and ch % 2 == 1
            if ch % 3: actual.append((a, int(idx[ch % M])))
        assert sorted(actual) == sorted(rows.get(row, [])), (k, m)
    print(f"k={k}: type table (incl. a=1) matches actual children for odd m < 20000")
def T(x): return x//2 if x % 2 == 0 else 3*x + 1
for m in range(5, 100000, 6):          # m ≡ 5 (mod 6)：奇且 ≡ 2 (mod 3)
    ch = (2*m - 1)//3
    assert ch < m and ch % 2 == 1 and T(ch) == 2*m and T(2*m) == m
print("a=1 children: (2m-1)/3 < m, T(child) = 2m, T(2m) = m  (m < 1e5, m ≡ 5 mod 6)")
c, kap5 = 0.80, 0.083241
def children(m, X):
    a = 2 if m % 3 == 1 else 1
    while (2**a*m - 1)//3 <= X:
        yield (2**a*m - 1)//3; a += 2
for X in [10**4, 10**6, 10**8]:
    cnt = 0; st = [5]; seen = set()
    while st:
        m = st.pop(); cnt += 1
        assert m not in seen; seen.add(m)
        st.extend(ch for ch in children(m, X) if ch % 3)
    print(f"X={X:.0e}: live nodes={cnt}  bound={kap5*(X/5)**c:.1f}")
    assert cnt >= kap5*(X/5)**c
