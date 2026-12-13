"""多型別版本：型別 = m mod 3^k（3 ∤ m）。對每個型別 t 與其 mod 3^{k+1} 的提升 u，
子節點 a（a ≥ 2，2^a u ≡ 1 mod 3），子型別 = ((2^a u − 1)/3) mod 3^k（若 ≡ 0 mod 3 則死）。
F(κ)_t = min_u Σ_a κ_{child}(3/2^a)^c。a 沿步長 2 的等差數列，子型別在 a 上週期 2·3^k（2 mod 3^{k+1} 的階），
所以總和 = (一個週期的和)/(1 − 2^{−c·2·3^k})。"""
import sys
def build(k):
    M, M1 = 3**k, 3**(k+1)
    types = [t for t in range(M) if t % 3]
    idx = {t: i for i, t in enumerate(types)}
    per = 2 * 3**k                      # 2 mod 3^{k+1} 的階
    table = {}                          # t -> list over lifts u of list of (a, child_index or None)
    for t in types:
        lifts = []
        for j in range(3):
            u = t + j*M
            a0 = 2 if u % 3 == 1 else 3
            lst = []
            for a in range(a0, a0 + per, 2):
                ch = (pow(2, a, M1*3) * u - 1) // 3 % M if False else ((pow(2, a, M1) * u - 1) % M1) // 3 % M
                lst.append((a, idx.get(ch)))
            lifts.append(lst)
        table[t] = lifts
    return types, idx, table, per
def F(kappa, c, k, types, idx, table, per):
    out = []
    geo = 1 / (1 - 2**(-c*per))
    for t in types:
        best = None
        for lst in table[t]:
            s = sum(kappa[ci] * (3 / 2**a)**c for a, ci in lst if ci is not None) * geo
            best = s if best is None else min(best, s)
        out.append(best)
    return out
def growth(c, k, iters=300):
    types, idx, table, per = build(k)
    kap = [1.0]*len(types)
    lam = 0
    for _ in range(iters):
        nk = F(kap, c, k, types, idx, table, per)
        lam = min(nk[i]/kap[i] for i in range(len(kap)))
        m = max(nk); kap = [x/m for x in nk]
    return lam, kap
if __name__ == "__main__":
    for k in range(1, int(sys.argv[1]) + 1):
        lo, hi = 0.2, 0.9
        for _ in range(30):
            mid = (lo + hi)/2
            if growth(mid, k, 150)[0] >= 1: lo = mid
            else: hi = mid
        print(f"k={k}: critical c ≈ {lo:.5f}", flush=True)
