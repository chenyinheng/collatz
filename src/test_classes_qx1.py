import sys
"""結果 21（qx+1 推廣，q 為奇質數且 2 是模 q² 的原根）的測試；以下為定理 19 測試的 q 版本。原說明：定理 19 的測試：模任意 M = 2^k 3^j N（gcd(N,6)=1）的每個類都含到達 1 的數。
構造：W = w · (gadget 序列)，gadget 依 N 的質因數輪流放置：
  型 I（ord_p(2) ∤ 2·3^∞）：一個 1，位於 S 或 S+Q（Q = 2·3^{A+j−1}）。
  型 II（ord_p(2) | 2·3^β）：兩個 1，變體 0 在 (S+x2, S+x3)，變體 1 在 (S+x2', S+x3')，
     x2 = 1, x2' = 0, 2^{x3} ≡ a (mod 3^{β+1})，a = 1+3s 使 χ(a)+3 ≠ χ(a+3) (mod p)，
     2^{x3'} ≡ 2^{x3} + 3 (mod 3^{m})，m = max(A+j−e, β+1)，e = gadget 之後的 1 個數。
E ≡ e0 (mod Q)，2^E ≡ c(W) + 3^A y (mod 3^{A+j})。所有變體的 c(W) mod 3^{A+j} 相同。
直接模擬驗證 n ≡ 目標、parity 字 = W、U^L(n) = 2^{E−L}。"""
import math, itertools, sys
q = int(sys.argv[1]) if len(sys.argv) > 1 else 5
OQ = None  # ord_q(2)，下面設定
def U(x): return x//2 if x % 2 == 0 else (q*x+1)//2
def ordmod(g, m):
    x, e = g % m, 1
    while x != 1: x = x*g % m; e += 1
    return e
def factor(n):
    f, p = [], 3
    while n > 1:
        while n % p == 0:
            if p not in f: f.append(p)
            n //= p
        p += 2
    return [x for x in f if q % x != 0]
def dlog2(u, mod3):  # 2^x ≡ u (mod mod3)，x ∈ [0, φ)
    phi = OQ*mod3//q; x, v = 0, 1
    while v != u % mod3:
        v = v*2 % mod3; x += 1
        assert x <= phi
    return x
def parity_word(r, k):
    w, x = [], r
    for _ in range(k): w.append(x & 1); x = U(x)
    return w
def c_of(W):
    """W 以稀疏形式 (L, 1 的位置列表) 或 0/1 列表表示。"""
    ones = W[1] if isinstance(W, tuple) else [i for i, b in enumerate(W) if b]
    c = 0
    for i in ones: c = q*c + 2**i
    return c
def W_len(W): return W[0] if isinstance(W, tuple) else len(W)
def W_ones(W): return W[1] if isinstance(W, tuple) else [i for i, b in enumerate(W) if b]
def typeII_params(p):
    o = ordmod(2, p); beta = 0
    while (OQ*q**beta) % o: beta += 1
    m0 = q**(beta+1)
    chi = lambda u: pow(2, dlog2(u, m0), p)
    for s in range(q**beta):
        a = 1 + q*s
        if (chi(a) + q - chi(a+q)) % p != 0:
            return beta, a
    raise AssertionError("no gadget (should be impossible)")
def build(N, k, j, r, G):
    """G 個 gadget（輪流取 N 的質因數）。回傳 (w, gadgets 描述, A, Q)。"""
    primes = factor(N)
    kinds = []
    for g in range(G):
        p = primes[g % len(primes)]
        o = ordmod(2, p)
        excluded = (OQ*q**60) % o == 0
        kinds.append(('II', p, typeII_params(p)) if excluded else ('I', p, None))
    w = parity_word(r, k); a = sum(w)
    A = a + sum(2 if kd[0] == 'II' else 1 for kd in kinds)
    return w, kinds, A
def construct(N, k, j, r, y, z, Gmax=40):
    for G in range(1, Gmax+1):
        w, kinds, A = build(N, k, j, r, G)
        Q = OQ*q**(A+j-1); M3 = q**(A+j)
        # 由後往前算 e（gadget 之後的 1 個數），並決定每個 gadget 的相對位置
        e_after = []; e = 0
        for kd in reversed(kinds):
            e_after.append(e); e += (2 if kd[0] == 'II' else 1)
        e_after.reverse()
        layouts = []  # 每個 gadget：(兩個變體的相對位置列表, 視窗長度)
        for kd, e in zip(kinds, e_after):
            if kd[0] == 'I':
                layouts.append(([[0], [Q]], 2*Q))
            else:
                beta, a = kd[2]; P = OQ*q**beta
                m = max(A + j - e, beta + 1); mod = q**m
                x3 = dlog2(a, q**(beta+1)) + P          # 2^{x3} ≡ a (mod 3^{β+1})，x3 ≥ P > 1
                t = dlog2((pow(2, x3, mod) + q) % mod, mod)
                per = OQ*q**(m-1)
                x3p = t + per*((2*P - t)//per + 1)      # ≥ 2P
                layouts.append(([[1, x3], [0, x3p]], x3p + 1))
        def word(choice):
            ones = [i for i, b in enumerate(w) if b]; S = len(w)
            for (vars_, win), ch in zip(layouts, choice):
                ones += [S + x for x in vars_[ch]]; S += win
            return (S, ones)
        W0 = word([0]*G); L = W_len(W0); c0 = c_of(W0) % M3
        e0 = dlog2((c0 + q**A * y) % M3, M3)
        E0 = e0 + Q*((L - e0)//Q + 1)
        # DP over Z/N
        inv3A = pow(pow(q, A, N), -1, N)
        # 各 gadget 兩個變體對 c(W) mod N 的貢獻（3^{之後的 1 個數}·2^{位置}）
        cw = c_of(w) * pow(q, A - sum(w), N) % N
        contrib = []; S = len(w)
        for (vars_, win), e in zip(layouts, e_after):
            opts = []
            for xs in vars_:
                cnt_after = len(xs)
                val = 0
                for idx, x in enumerate(xs):
                    val += pow(q, e + (len(xs) - 1 - idx), N) * pow(2, S + x, N)
                opts.append(val % N)
            contrib.append(opts); S += win
        reach = {cw % N: []}
        for opts in contrib:
            new = {}
            for v, ch in reach.items():
                for b in (0, 1):
                    new.setdefault((v + opts[b]) % N, ch + [b])
            reach = new
        reach = {(pow(2, E0, N) - v) * inv3A % N: ch for v, ch in reach.items()}
        if z % N in reach:
            W = word(list(reach[z % N])); c = c_of(W)
            assert c % M3 == c0, "gadget not 3-adically neutral"
            E = E0
            while 2**E <= c: E += Q*ordmod(pow(2, Q, N), N) if N > 1 else Q
            n = (2**E - c) // q**A
            assert q**A * n == 2**E - c and n > 0
            return n, W, E
    return None
partial = [0]
def check(N, k, j):
    cnt = 0; partial[0] = 0
    for r in range(2**k):
        for y in range(q**j):
            for z in range(N):
                res = construct(N, k, j, r, y, z)
                assert res is not None, (N, k, j, r, y, z)
                n, W, E = res
                assert n % 2**k == r and n % q**j == y and n % N == z
                L = W_len(W); ones = set(W_ones(W))
                if L <= 2_000_000:
                    x = n
                    for i in range(L):
                        assert (x & 1) == (1 if i in ones else 0); x = U(x)
                    assert x == 2**(E - L)
                else:
                    # 字太長無法完整模擬：檢查精確恆等式 3^A n + c(W) = 2^E（E ≥ L），
                    # 它等價於 n ≡ r_W (mod 2^L)，即 parity 字 = W 且 U^L(n) = 2^{E−L}；另模擬前 3000 步
                    A = len(ones)
                    assert q**A * n + c_of(W) == 2**E and E >= L
                    x = n
                    for i in range(3000):
                        assert (x & 1) == (1 if i in ones else 0); x = U(x)
                    partial[0] += 1
                cnt += 1
    print(f"q={q} N={N} k={k} j={j}: all {cnt} classes ok" + (f" ({partial[0]} by exact identity + 3000-step partial simulation)" if partial[0] else ""))

OQ = ordmod(2, q)
from math import gcd
assert q % 2 == 1 and q > 1 and gcd(q, (2**OQ - 1)//q) == 1, "q must be odd and non-Wieferich: gcd(q, (2^o-1)/q) = 1"
assert ordmod(2, q*q) == OQ*q
tests = {5: [(3,1,1),(7,1,1),(9,0,0),(11,0,0),(21,0,0),(13,0,0)],
         11: [(3,1,1),(5,0,0),(7,0,0)],
         13: [(3,1,0),(5,0,0)],
         3: [(7,1,1),(5,1,1)],
         7: [(3,1,1),(5,1,0),(9,0,0),(15,0,0),(127,0,0)],
         9: [(5,1,1),(7,1,0),(73,0,0)],
         15: [(7,1,1),(11,0,0),(31,0,0)],
         25: [(3,1,1),(11,0,0)],
         33: [(5,1,1),(7,0,0)]}[q]
if len(sys.argv) > 2:  # optional: a single N (with k = j = 0)
    tests = [(int(sys.argv[2]), 0, 0)]
for N, k, j in tests:
    check(N, k, j)
