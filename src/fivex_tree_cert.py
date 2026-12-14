"""Driver for src/fivex_tree_cert.c: computes rigorous lower bounds (mpmath intervals, rounded down to doubles)
w0_lo <= 5^c, h_lo <= 2^{-c}, tmax_lo <= 1 - 16^{-c} for rational c, then runs the C certificate.
Usage: python3 src/fivex_tree_cert.py k cnum/cden iters"""
import sys, subprocess, math
from mpmath import iv, mpf
k, cs, iters = sys.argv[1], sys.argv[2], sys.argv[3]
cn, cd = map(int, cs.split('/')); iv.dps = 40
c = iv.mpf(cn) / cd
def down(x):  # a double <= the interval's lower end
    f = float(x.a)
    while mpf(f) > x.a: f = math.nextafter(f, 0.0)
    return f
w0 = down(iv.mpf(5) ** c); h = down(iv.mpf(2) ** (-c)); tm = down(1 - iv.mpf(16) ** (-c))
args = ["./src/fivex_tree_cert.bin", k, repr(cn / cd), repr(w0), repr(h), repr(tm), iters]
print(" ".join(args), flush=True)
sys.exit(subprocess.call(args))
