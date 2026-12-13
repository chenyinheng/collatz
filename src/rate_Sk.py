"""3x+1：λ = lim |S_k|^{1/k} 的括號（S_k：長度 k、對所有 j ≤ k 有 3^{a_j} > 2^j 的 parity 字）。
下界：|S_{k+l}| ≥ |S_k||S_l|（串接保持條件），Fekete ⇒ λ = sup_k |S_k|^{1/k} ≥ |S_K|^{1/K}。
上界：|S_k|/2^k ≤ P(3^{a_k} > 2^k) ≤ φ(θ)^k，φ(θ) = 2^{−θ}(1+3^θ)/2（Chernoff；θ > 0 任意），故 λ ≤ 2φ(θ)。
全部用精確整數 + mpmath 區間算術。"""
import sys
from mpmath import iv, mpf
iv.dps = 30
K = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
cnt = {0: 1}
checkpoints = {}
for j in range(1, K+1):
    new = {}
    for a, c in cnt.items():
        for b in (0, 1):
            a2 = a + b
            if 3**a2 > 2**j: new[a2] = new.get(a2, 0) + c
    cnt = new
    if j in (10, 100, 1000, 2000, K): checkpoints[j] = sum(cnt.values())
# 串接測試（小範圍）：|S_{k+l}| ≥ |S_k||S_l|
def Sk(k):
    c = {0: 1}
    for j in range(1, k+1):
        n = {}
        for a, v in c.items():
            for b in (0, 1):
                if 3**(a+b) > 2**j: n[a+b] = n.get(a+b, 0) + v
        c = n
    return sum(c.values())
S = [None] + [Sk(k) for k in range(1, 61)]
for k in range(1, 30):
    for l in range(1, 30):
        assert S[k+l] >= S[k]*S[l]
print("supermultiplicativity checked for k,l < 30")
for j, s in sorted(checkpoints.items()):
    lo = iv.exp(iv.log(iv.mpf(s))/j)/2
    print(f"K={j}: |S_K|^(1/K)/2 >= {mpf(lo.a)}")
# 上界：θ = 0.488（有理數 61/125），區間計算 φ
th = iv.mpf(61)/125
phi = iv.exp(-th*iv.log(iv.mpf(2))) * (1 + iv.exp(th*iv.log(iv.mpf(3)))) / 2
print("phi(61/125) <=", mpf(phi.b))
# 直接檢查 |S_k|/2^k ≤ φ^k 在 k ≤ 60
for k in range(1, 61):
    assert iv.mpf(S[k]) / iv.mpf(2)**k <= phi**k or (iv.mpf(S[k])/iv.mpf(2)**k).b <= (phi**k).a
print("Chernoff bound checked k<=60")
