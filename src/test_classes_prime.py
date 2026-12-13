"""定理 18 的測試：對質數 p（ord_p(2) 不是 3^β 或 2·3^β），對每個 r mod 2^k、y mod 3^j、z mod p，
照證明的構造產生 n，直接模擬驗證 n ≡ (r, y, z)、前 |W| 步 parity 字 = W、U^{|W|}(n) = 2^m（因此到達 1）。
構造：W = w·v，w = r 的長度 k parity 字；v 中第 l 個 1 位於 q_l = k + (l·h + s_l)·Q（h = |H|，s_l ∈ [0,h)），
Q = 2·3^{A+j−1}，A = a + b。E ≡ e0 (mod Q) 使 2^E ≡ c(W) + 3^A y (mod 3^{A+j})，E = E0 + Q t。
另含和集引理的隨機測試：|A+B| ≥ min(p, |A|+1)（|B| ≥ 2）。"""
import itertools, random, sys
def U(x): return x//2 if x % 2 == 0 else (3*x+1)//2
def ordmod(g, m):
    x, e = g % m, 1
    while x != 1: x = x*g % m; e += 1
    return e
def parity_word(r, k):
    w, x = [], r
    for _ in range(k): w.append(x & 1); x = U(x)
    return w
def c_of(W):
    c = 0
    for i, b in enumerate(W):
        if b: c = 3*c + 2**i
    return c
# 和集引理隨機測試
random.seed(2)
for _ in range(3000):
    p = random.choice([5, 7, 11, 13, 17, 19, 23])
    A = set(random.sample(range(p), random.randint(1, p)))
    B = set(random.sample(range(p), random.randint(2, p)))
    S = {(x+y) % p for x in A for y in B}
    assert len(S) >= min(p, len(A)+1)
print("sumset lemma ok")
def construct(p, k, j, r, y, z, bmax=12):
    w = parity_word(r, k); a = sum(w)
    o = ordmod(2, p)
    for b in range(1, bmax+1):
        A = a + b; Q = 2*3**(A+j-1)
        D = __import__('math').gcd(Q, o); h = o // D
        # n mod p = 3^{-A}2^E − 3^{-A} c(W)；以 DP 搜尋 s_l
        inv3 = pow(3, -1, p)
        # 先固定 s=0 得到 W0 與 E0，再看 s_l、t 的改變如何影響 n mod p
        def build(svec):
            L = k + ((b+1)*h)*Q
            W = w + [0]*(L-k)
            for l, s in enumerate(svec, 1): W[k + (l*h + s)*Q] = 1
            return W
        W0 = build([0]*b); c0 = c_of(W0); L = len(W0)
        # E0：E ≥ L，2^E ≡ c0 + 3^A y (mod 3^{A+j})
        mod3 = 3**(A+j); target3 = (c0 + 3**A * y) % mod3
        E0 = next(E for E in range(L, L+Q) if pow(2, E, mod3) == target3)
        # 各個 1 的位置移動 s·Q：對 c(W) 的貢獻變化（mod p）；c(W) = Σ 3^{(之後的 1 個數)} 2^{q}
        # 位置 q_l 之後的 1 個數 = b − l
        base = (pow(2, E0, p) - c0) * pow(inv3, A, p) % p
        sets = []
        for l in range(1, b+1):
            q0 = k + (l*h)*Q
            opts = {}
            for s in range(h):
                delta = -(pow(3, b-l, p) * (pow(2, q0 + s*Q, p) - pow(2, q0, p))) * pow(inv3, A, p) % p
                opts.setdefault(delta, s)
            sets.append(opts)
        Eopts = {}
        for t in range(h):
            delta = (pow(2, E0 + t*Q, p) - pow(2, E0, p)) * pow(inv3, A, p) % p
            Eopts.setdefault(delta, t)
        # DP 和集
        reach = {base: ([], None)}
        for opts in sets:
            new = {}
            for v, (ss, _) in reach.items():
                for d, s in opts.items():
                    new.setdefault((v+d) % p, (ss+[s], None))
            reach = new
        for v, (ss, _) in reach.items():
            for d, t in Eopts.items():
                if (v + d) % p == z % p:
                    W = build(ss); c = c_of(W); E = E0 + t*Q
                    # 檢查 3-adic 條件仍滿足（移動是 Q 的倍數）
                    assert (pow(2, E, mod3) - c - 3**A*y) % mod3 == 0
                    n = (2**E - c) // 3**A
                    assert 3**A * n == 2**E - c and n > 0
                    return n, W, E
    return None
def check(p, k, j):
    cnt = 0
    for r in range(2**k):
        for y in range(3**j):
            for z in range(p):
                res = construct(p, k, j, r, y, z)
                assert res is not None, (p, k, j, r, y, z)
                n, W, E = res
                assert n % 2**k == r and n % 3**j == y and n % p == z
                x = n
                for bit in W:
                    assert (x & 1) == bit
                    x = U(x)
                assert x == 2**(E - len(W)), "U^{|W|}(n) = 2^m"
                cnt += 1
    print(f"p={p} k={k} j={j}: all {cnt} classes ok")
for p, k, j in [(5,2,1),(5,1,2),(11,1,1),(17,1,1),(23,2,1),(31,1,1),(41,1,0)]:
    check(p, k, j)
# 合數模數 N（定理 18 的推廣：N 與 6 互質，每個質因數都不被排除）：25、55、85、121、5·11·17
# 程式中的 p 參數即 N；ordmod(2, N) 與 pow(3, -1, N) 對合數同樣有效
# 另檢查和集引理的推廣：Y 含兩個差為單位的元素時 |X+Y| ≥ min(N, |X|+1)
import math
for _ in range(3000):
    N = random.choice([25, 35, 55, 77, 85, 121])
    X = set(random.sample(range(N), random.randint(1, N)))
    y1 = random.randrange(N)
    d = random.choice([u for u in range(1, N) if math.gcd(u, N) == 1])
    Y = {y1, (y1+d) % N} | set(random.sample(range(N), random.randint(0, 3)))
    S = {(x+y) % N for x in X for y in Y}
    assert len(S) >= min(N, len(X)+1)
print("generalized sumset lemma ok")
for N, k, j in [(25,1,1),(55,1,0),(85,1,0),(121,0,1),(935,0,0)]:
    check(N, k, j)
