"""嚴格上界：max_{1≤j≤K} B_j，B_j = (A_j/2)/(1 − 3^{A_j}/2^j)，A_j = floor(j/α)（最大的 a 使 3^a < 2^j），α = log2 3。
方法：α、ln2 的有理上下界（certify_cycle_bound 的 atanh 法），捨入到分母 D = 10^50（向外）。
x_j = j − A_j α ∈ (0,α)，1 − 3^{A_j}/2^j = 1 − 2^{−x_j} = 1 − e^{−y}（y = x_j ln2）≥ y − y²/2（y ≥ 0）。
用 x_lo = j − A α_hi、y_lo = x_lo·ln2_lo（y − y²/2 在 [0,1] 遞增；y ≥ 1 時改用下界 1/2）。"""
import sys; sys.path.insert(0, "src")
from fractions import Fraction as F
from certify_cycle_bound import atanh_bounds
K = int(sys.argv[1]); LIMIT = F(2)**int(sys.argv[2])
a2 = atanh_bounds(F(1, 3), 60); a32 = atanh_bounds(F(1, 5), 60)
ln2 = (2*a2[0], 2*a2[1]); ln3 = (ln2[0] + 2*a32[0], ln2[1] + 2*a32[1])
D = 10**50
al_lo = (ln3[0] / ln2[1] * D).__floor__(); al_hi = (ln3[1] / ln2[0] * D).__ceil__()   # α ∈ [al_lo, al_hi]/D
l2_lo = (ln2[0] * D).__floor__()
be_lo = (ln2[0] / ln3[1] * D).__floor__(); be_hi = (ln2[1] / ln3[0] * D).__ceil__()   # 1/α
assert al_lo < al_hi and al_hi - al_lo < 10
best = F(0); argbest = 0
for j in range(1, K + 1):
    A = j * be_lo // D
    assert A == j * be_hi // D, f"floor ambiguous at j={j}"
    # x_lo = j − A·α_hi  （以 D 為分母的整數）
    xD = j * D - A * al_hi
    assert xD > 0
    y = F(xD * l2_lo, D * D)
    # x ∈ (0, α)，y 可能 ≥ 1：此時 1 − e^{−y} ≥ 1 − e^{−1} > 1/2（e > 2）
    t = y - y*y/2 if y < 1 else F(1, 2)
    # 只在可能成為最大值時才做 Fraction 除法：先用浮點篩，再精確比較
    if A == 0: continue
    v = F(A, 2) / t
    if v > best: best, argbest = v, j
print(f"K={K}: rigorous max B_j <= {float(best):.6e} (at j={argbest}); < 2^{sys.argv[2]}: {best < LIMIT}")
