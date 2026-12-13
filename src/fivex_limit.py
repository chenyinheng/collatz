"""結果 15 加強：δ := lim_k |S5_k|/2^k 的嚴格上下界。
上界：|S5_k|/2^k 遞減（S5_{k+1} 的每個字的長度 k 前綴屬於 S5_k，每個前綴至多兩個延伸），故 δ ≤ |S5_K|/2^K。
下界：δ ≥ Σ_{a} N_K(a)/2^K · (1 − e^{−θ s(a)})，其中 N_K(a) 為 S5_K 中 a_K = a 的字數，s(a) = a log₂5 − K > 0。
（由結果 15 的有限時間上鞅 + Markov，從時刻 K 的狀態起算。）全部用 mpmath 區間算術。"""
from mpmath import iv
iv.dps = 40
K = 1200
cnt = {0: 1}
for j in range(1, K+1):
    new = {}
    for a, c in cnt.items():
        for b in (0, 1):
            a2 = a + b
            if 5**a2 > 2**j: new[a2] = new.get(a2, 0) + c
    cnt = new
tot = sum(cnt.values())
upper = iv.mpf(tot) / iv.mpf(2)**K
th = iv.mpf(6)/25
L5 = iv.log(iv.mpf(5))/iv.log(iv.mpf(2))
assert ((iv.exp(-th*(L5-1)) + iv.exp(th))/2).b < 1
lower = iv.mpf(0)
for a, c in cnt.items():
    s = a*L5 - K
    assert s.a > 0
    lower += iv.mpf(c)/iv.mpf(2)**K * (1 - iv.exp(-th*s))
print("K =", K)
print("delta <= ", upper.b)
print("delta >= ", lower.a)
