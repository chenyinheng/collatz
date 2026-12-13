"""獨立驗證 cycles_5x1*.c 的輸出：對每個 HIT 字 w，精確計算 x = c(w)/(2^L − 5^a)，
檢查為正整數、模擬 L 步的 parity 字等於 w 且回到 x；回報每個循環（以最小元素標識）。
另外以小範圍直接模擬做交叉驗證：n ≤ N 中，軌道回到自身的 n 只屬於這些循環。"""
import sys, re
def U(x): return x//2 if x % 2 == 0 else (5*x+1)//2
def c_of(w):
    c, after = 0, 0
    for i in range(len(w)-1, -1, -1):
        if w[i] == '1': c += 2**i * 5**after; after += 1
    return c
cycles = {}
dones = {}
for fn in sys.argv[1:]:
    for line in open(fn):
        m = re.match(r"HIT L=(\d+) a=(\d+) word=([01]+)", line)
        if m:
            L, a, w = int(m[1]), int(m[2]), m[3]
            assert len(w) == L and w.count('1') == a and w[0] == '1'
            assert 5**a < 2**L <= 6**a
            D = 2**L - 5**a; c = c_of(w)
            assert c % D == 0, (w,)
            x = c // D; assert x > 0
            y, par = x, []
            for _ in range(L):
                par.append(str(y & 1)); y = U(y)
            assert ''.join(par) == w and y == x, (w, x)
            orb = []; y = x
            while True:
                orb.append(y); y = U(y)
                if y == x: break
            cycles.setdefault(min(orb), (len(orb), sum(t & 1 for t in orb)))
        m = re.match(r"a=(\d+) done hits=(\d+)", line)
        if m: dones[int(m[1])] = int(m[2])
print("a values completed:", sorted(dones))
print("cycles found (min: (length, #odd)):", cycles)
# 交叉：直接模擬（Terras U）所有 n ≤ N，若 n 為某循環最小元則記錄
N = 200000
found = set()
for n in range(1, N+1):
    x = U(n); steps = 1
    while x > n and steps < 2000 and x < 10**30:
        x = U(x); steps += 1
    if x == n: found.add(n)
print("direct search: cycle minima <= %d with orbit returning within 2000 steps:" % N, sorted(found))
