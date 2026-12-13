"""在 T_p 的增長軌道中搜尋形如 Σ_{i<k} c·x^{b i}（區塊週期）乘上 x^s 再加小修正的元素。
簡化版：找軌道中的元素 e，使 e 的位元串（去掉低 L、高 H 位後）是週期 b 的重複。回報 (步數, b, 區塊, 重複次數)。"""
import sys; sys.path.insert(0, "src")
from poly_fp_general import mul, deg, orbit_type
p = int(sys.argv[1], 2)
def T(f): return f >> 1 if f & 1 == 0 else mul(p, f) ^ 1
def periodic(f, b):
    s = bin(f)[2:]
    if len(s) < 6*b: return None
    blk = s[:b]
    if s == (blk * (len(s)//b + 1))[:len(s)]: return blk, len(s)
    return None
seeds = [f for f in range(1, 1 << 10) if orbit_type(p, f, cap=3000, degcap=300)[0] == "grows"][:6]
print("growing seeds:", [bin(s) for s in seeds])
for seed in seeds[:3]:
    f = seed; hits = []
    for st in range(6000):
        for b in range(1, 9):
            r = periodic(f, b)
            if r and r[1] > 12: hits.append((st, b, r[0], r[1])); break
        f = T(f)
    print(bin(seed), hits[:12])
