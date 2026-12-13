"""Test for Result 22: for Wieferich q (1093, 3511), the numbers reaching 1 under
U_q are exactly 2^a and 2^a(2^e-1)/q (o_q | e).
(1) Check the Wieferich property and o_q.
(2) Backward tree to depth 2: for every odd node m = (2^e-1)/q (e <= EMAX), check
    that 2^{a+1} m == 1 (mod q) has no solution a <= AMAX.
    (Second-level odd children would need this.)
(3) Forward: for n <= NMAX, simulate up to STEPS steps; any n that hits a power of 2
    must have the claimed form.
(4) Counterexample to Theorem 21 extended to Wieferich q: list the classes mod q
    that contain no element of the claimed set."""
import sys
def order(q):
    x,k=2%q,1
    while x!=1: x=x*2%q; k+=1
    return k
for q in (1093,3511):
    o=order(q)
    assert pow(2,q-1,q*q)==1 and pow(2,o,q*q)==1
    # (2) the odd node m=(2^e-1)/q is divisible by q, so 2^{a+1} m == 0 != 1 (mod q)
    bad=0
    for e in range(o,20*o+1,o):
        m=(2**e-1)//q
        assert (2**e-1)%q==0 and m%2==1
        assert m%q==0
        r=m%q
        for a in range(0,3*o):
            if (pow(2,a+1,q)*r)%q==1: bad+=1
    assert bad==0
    # (3) forward simulation
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 200000
    STEPS=400; hits=0
    def ispow2(x): return x&(x-1)==0
    def claimed(n):
        while n%2==0: n//=2
        if n==1: return True
        t=q*n+1
        return ispow2(t)
    for n in range(1,NMAX+1):
        x=n
        for s in range(STEPS):
            if ispow2(x):
                hits+=1; assert claimed(n),(q,n); break
            x = x//2 if x%2==0 else (q*x+1)//2
    # (4) residues mod q of reachers: powers of 2 give <2>, the others give 0
    H={pow(2,i,q) for i in range(o)}
    missing=q-1-len(H)
    print(f"q={q}: Wieferich ok, o_q={o}, depth-2 test ok, forward n<={NMAX}: {hits} hit a power of 2, all of the claimed form; "
          f"{missing} nonzero classes mod q contain no reacher (expected)")
