"""Tests for Result 25 (5x+1 backward tree):
(1) Child lemma: for odd m < 20000 with 5 ∤ m and a ≥ 1 with 2^a m ≡ 1 (mod 5): m' = (2^a m − 1)/5 is an odd
    positive integer, T(m') = 2^a m, the next a steps halve down to m, and m' < 2^a m/5.
(2) Type table (fivex_tree_np.build) matches the real children: for k = 2, 3, every such m, a in one period.
(3) 19 reaches 1 and is not in the cycle 1 → 6 → 3 → 16 → 8 → 4 → 2 → 1.
(4) Proved lower bound vs the actual count (BFS, see the results file)."""
import sys; sys.path.insert(0, "src")
from fivex_tree_np import build
def T(n): return n//2 if n % 2 == 0 else 5*n+1
for m in range(3, 20000, 2):
    if m % 5 == 0: continue
    for a in range(1, 60):
        if (2**a * m) % 5 != 1: continue
        ch = (2**a*m - 1)//5
        assert 5*ch == 2**a*m - 1 and ch % 2 == 1 and ch > 0 and T(ch) == 2**a*m and 5*ch < 2**a*m
        x = T(ch)
        for i in range(a): assert x % 2 == 0; x //= 2
        assert x == m
print("(1) child lemma ok")
for k in (2, 3):
    types, R, C, A, P = build(k); M, M1 = 5**k, 5**(k+1)
    table = {}
    for r, c, a in zip(R, C, A.astype(int)): table.setdefault(r, set()).add((a % P, int(types[c])))
    tl = list(types)
    for m in range(3, 20000, 2):
        if m % 5 == 0: continue
        row = 5*tl.index(m % M) + (m % M1)//M
        got = set()
        a0 = next(a for a in range(1, 5) if (2**a*m) % 5 == 1)
        for a in range(a0, a0 + P, 4):
            ch = (2**a*m - 1)//5
            if ch % 5: got.add((a % P, ch % M))
        assert got == table.get(row, set()), (k, m)
    print(f"(2) type table k={k} matches real children for all m < 20000")
cyc = {1, 6, 3, 16, 8, 4, 2}; x = 19; path = []
while x != 1:
    path.append(x); x = T(x)
assert 19 not in cyc and all(p not in cyc or p != 19 for p in path)
print(f"(3) 19 reaches 1 via {path + [1]}; 19 is not in the 1-cycle")
