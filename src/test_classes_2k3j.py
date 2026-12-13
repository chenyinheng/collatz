"""每個 r mod 2^k 3^j：在 m ≡ m₀ (mod 2·3^{a−1}) 中找 m 使 n_m ≡ r (mod 3^j)；a = 0 時用 2^k × (k=1 構造的奇數到達者)。"""
def U(x): return (3*x + 1)//2 if x & 1 else x//2
def pv(x, k):
    v = []
    for _ in range(k): v.append(x & 1); x = U(x)
    return v
def c_of(w):
    a = c = 0
    for i, b in enumerate(w):
        if b: c = 3*c + 2**i; a += 1
    return a, c
def reacher(r, k, j):
    """回傳 n ≡ r (mod 2^k 3^j)、到達 1，並回傳驗證用的 (n, m, k')"""
    M2, M3 = 2**k, 3**j
    w = pv(r % M2 if r % M2 else M2, k); a, c = c_of(w)
    if a == 0:     # r ≡ 0 (mod 2^k)：n = 2^k · n'，n' 奇、n' ≡ r·2^{−k} (mod 3^j)
        t = (r * pow(2, -k, M3)) % M3 if j else 0
        n1, m1, _ = reacher_odd(t, j)
        return n1 * M2
    per = 2 * 3**(a - 1)
    m = 0
    while (pow(2, k + m, 3**a) - c) % 3**a: m += 1
    for _ in range(3**j + 1):
        if 2**(k + m) > c:
            n = (2**(k + m) - c)//3**a
            if n % M3 == r % M3:
                assert n % M2 == r % M2
                x = n
                for _ in range(k): x = U(x)
                assert x == 2**m
                return n
        m += per
    raise AssertionError("not found", r, k, j)
def reacher_odd(t, j):
    # 奇數 n ≡ t (mod 3^j)：k = 1、r = 1（w = (1)），即 n ≡ 1 (mod 2)
    k = 1; M = 2 * 3**j
    r = next(x for x in range(M) if x % 2 == 1 and x % 3**j == t % 3**j)
    return reacher(r, 1, j), None, None
cnt = 0
for k in range(1, 7):
    for j in range(0, 5):
        for r in range(2**k * 3**j):
            n = reacher(r, k, j)
            assert n % (2**k * 3**j) == r and n > 0
            cnt += 1
print("every class mod 2^k 3^j (k<=6, j<=4) has a constructed reacher;", cnt, "classes")
