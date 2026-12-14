"""Test for Result 24: for each class r mod M = 2^k 3^j N, the map
m (odd, 3 ∤ m, reaches 1) ↦ n = (2^E m − c(W(v)))/3^A is injective, with n ≡ r (mod M),
U^L(n) = 2^{E−L} m (so n reaches 1) and n ≤ K m, where K = 2^{L+2A+Q−1}/3^A.
Reuses the construction helpers of src/test_classes_all_moduli.py (Result 19)."""
import sys, os
src = open(os.path.join(os.path.dirname(__file__), 'test_classes_all_moduli.py')).read()
exec(src[:src.index('def construct')])   # U, ordmod, factor, dlog2, parity_word, c_of, typeII_params, build

def layout(N, k, j, r, y):
    """Smallest G whose 2^G variants cover all of Z/N (independent of m and E)."""
    for G in range(1, 60):
        w, kinds, A = build(N, k, j, r, G)
        Q = 2*3**(A+j-1); M3 = 3**(A+j)
        e_after = []; e = 0
        for kd in reversed(kinds):
            e_after.append(e); e += (2 if kd[0] == 'II' else 1)
        e_after.reverse()
        lays = []
        for kd, e in zip(kinds, e_after):
            if kd[0] == 'I':
                lays.append(([[0], [Q]], 2*Q))
            else:
                beta, a = kd[2]; P = 2*3**beta
                mm = max(A + j - e, beta + 1); mod = 3**mm
                x3 = dlog2(a, 3**(beta+1)) + P
                t = dlog2((pow(2, x3, mod) + 3) % mod, mod)
                per = 2*3**(mm-1)
                x3p = t + per*((2*P - t)//per + 1)
                lays.append(([[1, x3], [0, x3p]], x3p + 1))
        def word(choice, w=w, lays=lays):
            ones = [i for i, b in enumerate(w) if b]; S = len(w)
            for (vars_, win), ch in zip(lays, choice):
                ones += [S + x for x in vars_[ch]]; S += win
            return (S, ones)
        # sumset of c(W(v)) mod N over all v
        reach = {0: []}
        for g in range(G):
            new = {}
            for val, ch in reach.items():
                for b in (0, 1):
                    ch2 = ch + [b]
                    cc = c_of(word(ch2 + [0]*(G - g - 1)))
                    new.setdefault(cc % N, ch2)  # full c mod N (only the last gadget's choice differs)
            reach = new
        # recompute exactly: the c(W(v)) mod N for each representative
        full = {}
        for ch in reach.values():
            full.setdefault(c_of(word(ch)) % N, ch)
        if len(full) == N:
            return w, A, Q, M3, word, full, G
    raise AssertionError("no layout")

def run(N, k, j, B):
    M = 2**k * 3**j * N
    live = [m for m in range(1, B+1, 2) if m % 3]
    tot = 0
    for r in range(2**k):
        for y in range(3**j):
            w, A, Q, M3, word, full, G = layout(N, k, j, r, y)
            W0 = word([0]*G); L = W0[0]; c0 = c_of(W0)
            for ch in full.values():
                assert c_of(word(ch)) % M3 == c0 % M3      # (i)
            Emin = L + 2*A
            for z in range(N):
                seen = {}
                for m in live:
                    e0 = dlog2((c0 + 3**A * y) * pow(m, -1, M3) % M3, M3)
                    E = Emin + ((e0 - Emin) % Q)
                    # pick v with n ≡ z (mod N): n ≡ (2^E m − c) 3^{−A}
                    target_c = (pow(2, E, N) * m - z * pow(3, A, N)) % N
                    W = word(full[target_c]); c = c_of(W)
                    n = (2**E * m - c) // 3**A
                    assert 3**A * n == 2**E * m - c and n > 0
                    assert n % 2**k == r and n % 3**j == y and n % N == z
                    assert 3**A * n < 2**(Emin + Q - 1) * m + 1 and E <= Emin + Q - 1
                    ones = set(W[1]); x = n
                    for i in range(L):
                        assert (x & 1) == (1 if i in ones else 0); x = U(x)
                    assert x == 2**(E - L) * m
                    assert n not in seen; seen[n] = m
                    tot += 1
            print(f"N={N} k={k} j={j} r={r} y={y}: G={G}, L={L}, A={A}, Q={Q}, log2 K={Emin+Q-1-A*1.584962500721156:.1f}; "
                  f"{N} classes x {len(live)} targets m: all ok, injective")
    print(f"M={M}: {tot} (class, m) pairs ok")

CASES = [(5, 1, 1, 300), (7, 1, 1, 300), (11, 1, 0, 300), (35, 0, 0, 100)]
if len(sys.argv) > 1:  # optional: a single case N k j B
    CASES = [tuple(map(int, sys.argv[1:5]))]
for N, k, j, B in CASES:
    run(N, k, j, B)
