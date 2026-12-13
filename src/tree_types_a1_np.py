"""tree_types_np.py 的變體：m ≡ 2 (mod 3) 時也納入 a = 1 的子節點 (2m−1)/3 < m（結果 10‴）。浮點，非嚴格，用於選 k、c 與 κ。
rows[(t,j)] 列出 (a 在一週期中的偏移, 子型別 index)；W_c[(t,j), s] = Σ (3/2^a)^c / (1 − 2^{−cP})。"""
import sys, numpy as np
def build(k):
    M, M1 = 3**k, 3**(k+1); P = 2*3**k
    types = np.array([t for t in range(M) if t % 3]); T = len(types)
    idx = -np.ones(M, dtype=np.int64); idx[types] = np.arange(T)
    R, C, A = [], [], []
    for ti, t in enumerate(types):
        for j in range(3):
            u = int(t) + j*M; a0 = 2 if u % 3 == 1 else 1   # 含 a = 1 的較小子節點 (2m−1)/3（m ≡ 2 mod 3）
            a = np.arange(a0, a0 + P, 2)
            pw = np.array([pow(2, int(x), M1) for x in a], dtype=object)
            ch = np.array([((int(p)*u - 1) % M1)//3 % M for p in pw])
            live = ch % 3 != 0
            R += [3*ti + j]*int(live.sum()); C += list(idx[ch[live]]); A += list(a[live])
    return types, idx, np.array(R), np.array(C), np.array(A, dtype=float), P
def matrix(c, T, R, C, A, P):
    from scipy.sparse import coo_matrix
    w = (3.0 / 2.0**A)**c / (1 - 2.0**(-c*P))
    return coo_matrix((w, (R, C)), shape=(3*T, T)).tocsr()
def growth(c, data, iters=300):
    types, idx, R, C, A, P = data; T = len(types)
    W = matrix(c, T, R, C, A, P); kap = np.ones(T)
    for _ in range(iters):
        nk = (W @ kap).reshape(T, 3).min(axis=1)
        lam = (nk / kap).min(); kap = nk / nk.max()
    return lam, kap
if __name__ == "__main__":
    for k in map(int, sys.argv[1:]):
        data = build(k); lo, hi = 0.3, 0.9
        for _ in range(25):
            mid = (lo+hi)/2
            if growth(mid, data, 200)[0] >= 1: lo = mid
            else: hi = mid
        print(f"k={k}: critical c ≈ {lo:.5f}", flush=True)
