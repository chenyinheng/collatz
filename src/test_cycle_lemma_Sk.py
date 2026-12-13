"""結果 17 加強的測試：
(1) 循環引理：和 > 0 的實數序列至少有一個旋轉的所有部分和 > 0（隨機測試 + parity 字窮舉 k ≤ 14）。
(2) U_k/k ≤ |S_k| ≤ U_k，U_k = #{長度 k 的字：3^{a} > 2^k} = Σ_{a ≥ m} C(k,a)，m = a_min(k)。
(3) 2^{k H(m/k)}/(k(k+1)) ≤ |S_k| ≤ 2^{k H(c)}，c = log_3 2（以對數比較）。"""
import math, random, itertools
L3 = math.log2(3)
def ok_prefix(xs):
    s = 0
    for x in xs:
        s += x
        if s <= 0: return False
    return True
random.seed(1)
for _ in range(20000):
    k = random.randint(1, 12)
    xs = [random.choice([L3-1, -1.0]) for _ in range(k)]
    if sum(xs) > 0:
        assert any(ok_prefix(xs[i:]+xs[:i]) for i in range(k))
# 窮舉：每個 3^a>2^k 的字的旋轉類都含 S_k 的元素（用精確整數判斷）
def inS(w):
    a = 0
    for j, b in enumerate(w, 1):
        a += b
        if 3**a <= 2**j: return False
    return True
for k in range(1, 15):
    for w in itertools.product((0,1), repeat=k):
        if 3**sum(w) > 2**k:
            assert any(inS(w[i:]+w[:i]) for i in range(k)), (k, w)
print("cycle lemma: ok")
def Sk_counts(K):
    cnt = {0: 1}; out = [1]
    for j in range(1, K+1):
        new = {}
        for a, c in cnt.items():
            for b in (0, 1):
                if 3**(a+b) > 2**j: new[a+b] = new.get(a+b, 0) + c
        cnt = new; out.append(sum(cnt.values()))
    return out
S = Sk_counts(400)
c = math.log(2)/math.log(3)
H = lambda p: -p*math.log2(p) - (1-p)*math.log2(1-p)
for k in range(1, 401):
    m = next(a for a in range(k+1) if 3**a > 2**k)
    U = sum(math.comb(k, a) for a in range(m, k+1))
    assert U <= k*S[k] and S[k] <= U, k
    if m < k:
        assert k*H(m/k) - math.log2(k*(k+1)) <= math.log2(S[k]) + 1e-9
    assert math.log2(S[k]) <= k*H(c) + 1e-9
print("U_k/k <= |S_k| <= U_k and entropy bounds: ok for k <= 400")
print("2^{H(c)}/2 =", 2**H(c)/2)
