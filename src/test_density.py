import sys; sys.path.insert(0, "src")
from residue_descent import S_count, B_bound
X = 2*10**6
sig = []
for n in range(1, X + 1):
    if n == 1: sig.append(10**9); continue
    x = n; s = 0
    while x >= n:
        x = (3*x + 1)//2 if x & 1 else x//2; s += 1
    sig.append(s)
sc = S_count(40)
for k in (5, 10, 15, 20, 30):
    cnt = sum(1 for s in sig if s > k)
    bound = float(B_bound(k)) + sc[k-1] * (X / 2**k + 1)
    print(f"k={k}: #{{n<=X: sigma>k}} = {cnt}, bound = {bound:.1f}, ratio actual/X = {cnt/X:.5f}, |S_k|/2^k = {sc[k-1]/2**k:.5f}")
    assert cnt <= bound
