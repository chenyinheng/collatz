"""5x+1 backward tree, typed mod 5^k (floating point, not rigorous; used to pick k, c and kappa).
Live node m: odd, 5 ∤ m. Children m'_a = (2^a m − 1)/5, a ≥ 1, 2^a m ≡ 1 (mod 5); m'_a < 2^a m/5.
The child type mod 5^k is determined by u = m mod 5^{k+1} and a mod P, P = ord_{5^{k+1}}(2) = 4·5^k.
Condition for the induction: Σ_a κ_child (5/2^a)^c ≥ κ_t for each (type, lift), and max κ ≤ 1 − 16^{−c}."""
import sys, numpy as np
from scipy.sparse import coo_matrix
def build(k):
    M, M1 = 5**k, 5**(k+1); P = 4*5**k
    types = np.array([t for t in range(M) if t % 5]); T = len(types)
    idx = -np.ones(M, dtype=np.int64); idx[types] = np.arange(T)
    pw = [pow(2, a, M1) for a in range(P+4)]
    R, C, A = [], [], []
    for ti, t in enumerate(types):
        for j in range(5):
            u = int(t) + j*M
            a0 = next(a for a in range(1, 5) if pow(2, a, 5)*u % 5 == 1)
            for a in range(a0, a0 + P, 4):
                ch = ((pw[a]*u - 1) % M1)//5 % M
                if ch % 5:
                    R.append(5*ti + j); C.append(idx[ch]); A.append(a)
    return types, np.array(R), np.array(C), np.array(A, dtype=float), P
def growth(c, data, iters=400):
    types, R, C, A, P = data; T = len(types)
    w = (5.0/2.0**A)**c/(1 - 2.0**(-c*P))
    W = coo_matrix((w, (R, C)), shape=(5*T, T)).tocsr(); kap = np.ones(T)
    for _ in range(iters):
        nk = (W @ kap).reshape(T, 5).min(axis=1)
        lam = (nk/kap).min(); kap = nk/nk.max()
    return lam, kap
def crit(data):
    lo, hi = 0.3, 1.0
    for _ in range(30):
        mid = (lo+hi)/2
        if growth(mid, data)[0] >= 1: lo = mid
        else: hi = mid
    return lo
if __name__ == "__main__":
    for k in map(int, sys.argv[1:]):
        d = build(k); print(f"k={k}: types={len(d[0])}, critical exponent ≈ {crit(d):.4f}", flush=True)
