"""π(X) 下界：5 的反向樹中「活」節點（奇數、非 3 的倍數）計數。
子節點：m' = (2^a m − 1)/3，a ≥ 2、2^a m ≡ 1 (mod 3)。"""
import sys, math
from mpmath import iv
def children(m, X):
    out = []
    a = 2 if m % 3 == 1 else 3
    while (2**a * m - 1) // 3 <= X:
        out.append((a, (2**a * m - 1)//3)); a += 2
    return out
def T(n): return n//2 if n % 2 == 0 else 3*n + 1
# 測試 1：每個三元組恰一個死子節點，且位置固定；子節點 > m；子節點正向 a+1 步回到 m
for m in range(5, 20000, 2):
    if m % 3 == 0: continue
    ch = children(m, m * 2**40)
    dead = [i for i, (a, c) in enumerate(ch) if c % 3 == 0]
    assert all(c > m and c % 2 == 1 for a, c in ch)
    for a, c in ch[:6]:
        x = c
        for _ in range(a + 1): x = T(x)
        assert x == m
    pos = {i % 3 for i in dead}
    assert len(pos) == 1 and all(sum(1 for i in dead if i // 3 == q) == 1 for q in range(len(ch)//3))
print("test1 OK (one dead per triple, fixed position; children > m; forward check)")
# 測試 2：實際計數 vs 下界 κ (X/5)^c
c = 0.33; kappa = 1 - 4**(-c)
for X in [10**3, 10**5, 10**7, 10**9]:
    cnt = 0; stack = [5]
    while stack:
        m = stack.pop(); cnt += 1
        for a, ch in children(m, X):
            if ch % 3: stack.append(ch)
    lb = kappa * (X/5)**c
    print(f"X={X:.0e}: live nodes={cnt}, bound={lb:.1f}, ok={cnt >= lb}")
# 嚴格檢查 S_min(c) ≥ 1（c = 33/100），區間算術
iv.dps = 50
cc = iv.mpf(33)/100
S = iv.mpf(3)**cc * (iv.mpf(2)**(-5*cc) + iv.mpf(2)**(-7*cc)) / (1 - iv.mpf(2)**(-6*cc))
print("S_min(0.33) in", S, " >= 1:", S.a >= 1)
K = 1 - iv.mpf(4)**(-cc); print("kappa in", K)
