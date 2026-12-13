import sys; sys.path.insert(0, "src")
from tree_types import build
k = 4; M = 3**k
types, idx, table, per = build(k)
# 1. 型別表對實際數字正確：m 奇、3∤m，提升 u = m mod 3^{k+1}，第 i 個 a 的子節點 mod 3^k 與表一致（含死）
for m in range(5, 40000, 2):
    if m % 3 == 0: continue
    t = m % M; u = m % (3*M); lst = table[t][(u - t)//M]
    a0 = 2 if m % 3 == 1 else 3
    for i, (a, ci) in enumerate(lst + [(a + per, ci) for a, ci in lst][:5]):
        assert a == a0 + 2*i
        ch = (2**a * m - 1)//3
        if ci is None: assert ch % 3 == 0
        else: assert ch % 3 != 0 and types[ci] == ch % M
print("type table matches actual children (incl. periodicity) for m < 40000")
# 2. 下界與實際計數
c = 0.44; kap5 = 0.171745
def children(m, X):
    a = 2 if m % 3 == 1 else 3
    while (2**a*m - 1)//3 <= X:
        yield (2**a*m - 1)//3; a += 2
for X in [10**4, 10**6, 10**8, 10**10]:
    cnt = 0; st = [5]
    while st:
        m = st.pop(); cnt += 1
        st.extend(ch for ch in children(m, X) if ch % 3)
    print(f"X={X:.0e}: live={cnt}  bound={kap5*(X/5)**c:.1f}")
