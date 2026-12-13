"""後向限制：若存在 m < n、j ≥ 1 使 U^j(m) = n，則 n 不是最小反例。
對 parity vector w（長 j、a 個奇數步、3^a > 2^j），n 沿 w 有前像 ⇔ 2^j n ≡ c(w) (mod 3^a) 且 2^j n > c(w)。
E_h = 被某個 a ≤ h 的 w 排除的 n mod 3^h；A_h = 其補集。"""
import sys
from itertools import product

def c_of(w):
    a = c = 0
    for i, b in enumerate(w):
        if b: c = 3*c + 2**i; a += 1
    return a, c

def excluded_classes(h):
    """回傳 (集合 E_h ⊂ Z/3^h, 最大的 c(w)/2^j)"""
    mod = 3**h; E = set(); maxratio = 0.0
    for a in range(1, h + 1):
        for j in range(a, 10**9):
            if 3**a <= 2**j: break
            for w in product((0, 1), repeat=j):
                if sum(w) != a: continue
                _, c = c_of(w)
                maxratio = max(maxratio, c / 2**j)
                n0 = c * pow(2**j, -1, 3**a) % 3**a     # n ≡ n0 (mod 3^a)
                for t in range(3**(h - a)): E.add(n0 + t * 3**a)
    return E, maxratio

def U(x): return (3*x + 1)//2 if x & 1 else x//2

def has_smaller_pred_brute(n, h):
    """向後搜尋：前像 2y（若 y 偶步）與 (2y-1)/3（若 y≡2 mod 3，奇步），奇步數 ≤ h、值 < n 時回傳 True。
    只要找 3^a > 2^j 的路徑：沿路追蹤 (a, j)。"""
    stack = [(n, 0, 0)]
    while stack:
        y, a, j = stack.pop()
        if j >= 1 and y < n and 3**a > 2**j: return True
        if j > 2 * h + 2: continue
        stack.append((2*y, a, j + 1))
        if y % 3 == 2 and a < h:
            m = (2*y - 1)//3
            if m >= 1 and m % 2 == 1: stack.append((m, a + 1, j + 1))
    return False

if __name__ == "__main__":
    for h in range(1, 8):
        E, mr = excluded_classes(h)
        A = 3**h - len(E)
        # 驗證：對 n 在 [200, 200+3^h*20) 範圍，n mod 3^h ∈ E_h ⇔ 暴力找到小前像（只用 a ≤ h, 3^a > 2^j 的路徑）
        for n in range(200, 200 + 3**h * 20):
            assert ((n % 3**h) in E) == has_smaller_pred_brute(n, h), (h, n)
        print(f"h={h}: |A_h|={A}/{3**h} = {A/3**h:.4f}, max c/2^j = {mr:.3f}  (brute check OK)")
