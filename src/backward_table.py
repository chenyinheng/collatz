"""|A_h|：mod 3^h 中沒有『更小前像』的類數。E_h = ∪_{a≤h} (R_a 提升到 mod 3^h)。"""
import sys; sys.path.insert(0, "src")
from itertools import combinations
from backward_mod3 import excluded_classes
H = int(sys.argv[1]) if len(sys.argv) > 1 else 13

def residues_for_a(a):
    R = set(); mx = 0.0; j = a
    while 3**a > 2**j:
        inv = pow(2**j, -1, 3**a)
        for ones in combinations(range(j), a):
            c = sum(2**i * 3**(a - 1 - idx) for idx, i in enumerate(ones))
            mx = max(mx, c / 2**j); R.add(c * inv % 3**a)
        j += 1
    return R, mx

N = 3**H; mark = bytearray(N); mxall = 0.0
for a in range(1, H + 1):
    R, mx = residues_for_a(a); mxall = max(mxall, mx); m = 3**a
    for r in R: mark[r::m] = b"\x01" * len(range(r, N, m))
    A = (N - sum(mark)) // 3**(H - a)
    if a <= 7: assert 3**a - len(excluded_classes(a)[0]) == A
    print(f"h={a:2d} |R_h|={len(R):6d} |A_h|={A} density={A/3**a:.5f} max c/2^j so far={mxall:.2f}", flush=True)
