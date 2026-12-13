"""每個 r mod 2^k 中構造到達 1 的 n：w = r 的前 k 個 parity，a = #1，c = c(w)；
取最小 m ≥ 0 使 2^{k+m} ≡ c (mod 3^a)，n = (2^{k+m} − c)/3^a。檢查 n ≡ r (mod 2^k)、n > 0、U^k(n) = 2^m、n 到達 1。"""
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
def reaches1(n):
    s = 0
    while n != 1:
        n = U(n); s += 1
        if s > 10**6: return False
    return True
worst = 0
for k in range(1, 13):
    for r in range(2**k):
        w = pv(r if r else 2**k, k); a, c = c_of(w)
        if a == 0:
            n = 2**k if r == 0 else None; assert r == 0; m = 0
        else:
            assert c % 3 != 0
            m = 0
            while (pow(2, k + m, 3**a) - c) % 3**a: m += 1
            assert m < 2 * 3**(a - 1)
            n = (2**(k + m) - c)//3**a
        assert n > 0 and n % 2**k == r % 2**k and pv(n, k) == w
        x = n
        for _ in range(k): x = U(x)
        assert x == 2**m          # 之後 m 次除以 2 到達 1
        worst = max(worst, m)
print("all classes mod 2^k (k <= 12) contain a constructed n reaching 1; max m used:", worst)
