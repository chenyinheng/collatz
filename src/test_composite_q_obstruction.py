"""Test for Result 23 (odd q > 1, composite allowed).
Claim (obstruction): if g(q) = gcd(q, (2^{o}-1)/q) > 1 (o = ord_q(2)), then every n <= NMAX
whose orbit hits a power of 2 has the form 2^a or 2^a(2^e-1)/q (o | e).
Comparison: when g(q) = 1, reachers of other forms (A >= 2) should exist in large numbers.
Forward simulation: n <= NMAX, at most STEPS steps, stopping early when x > XCAP (to avoid huge numbers)."""
import sys
from math import gcd
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
STEPS, XCAP = 3000, 10**60
def order(q):
    x, k = 2 % q, 1
    while x != 1: x = x*2 % q; k += 1
    return k
def ispow2(x): return x & (x-1) == 0
for q in range(3, 200, 2):
    o = order(q); g = gcd(q, (2**o - 1)//q)
    nreach = nother = 0
    for n in range(1, NMAX+1):
        x = n
        for s in range(STEPS):
            if ispow2(x):
                nreach += 1
                m = n
                while m % 2 == 0: m //= 2
                if not (m == 1 or ispow2(q*m+1)): nother += 1
                break
            if x > XCAP: break
            x = x//2 if x % 2 == 0 else (q*x+1)//2
    flag = ""
    if g > 1:
        assert nother == 0, (q, nother)
        flag = "  <-- obstructed: all reachers have the form 2^a or 2^a(2^e-1)/q (consistent)"
    print(f"q={q:3d} o={o:3d} g={g:3d} reach(<= {NMAX})={nreach:6d} other forms (A>=2)={nother:6d}{flag}")
