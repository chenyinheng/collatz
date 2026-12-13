"""推廣：T_p(f) = f/x（f(0)=0）或 p·f + 1（f(0)=1），p ∈ F₂[x]、p(0) = 1。
觀察各種 p 的軌道：是否到達 1、循環、或次數持續上升。"""
import sys
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def deg(f): return f.bit_length() - 1
def orbit_type(p, f, cap=4000, degcap=600):
    seen = {}
    for s in range(cap):
        if f in seen: return ("cycle", min(seen, key=lambda z: (deg(z), z)), s - seen[f])
        seen[f] = s
        f = f >> 1 if f & 1 == 0 else mul(p, f) ^ 1
        if deg(f) > degcap: return ("grows", None, None)
    return ("unknown", None, None)
if __name__ == "__main__":
    for p in [0b11, 0b111, 0b101, 0b1011, 0b1101, 0b1001, 0b10011, 0b11111]:
        stats = {}; cycles = set()
        for f in range(1, 1 << 12):
            t, m, L = orbit_type(p, f)
            stats[t] = stats.get(t, 0) + 1
            if t == "cycle": cycles.add((m, L))
        print(f"p={bin(p)} deg {deg(p)}: {stats}; cycles(min elt, len) = {sorted(cycles)[:8]}")
