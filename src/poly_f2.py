"""F_2[x] 類比：多項式以整數位元表示（bit i = x^i 係數）。
T(f) = f/x（f(0)=0），否則 (x+1)f + 1。"""
def T(f): return f >> 1 if f & 1 == 0 else ((f << 1) ^ f ^ 1)
def deg(f): return f.bit_length() - 1
def steps_to_1(f, cap=10**6):
    s = 0; mxdeg = deg(f)
    while f != 1:
        f = T(f); s += 1; mxdeg = max(mxdeg, deg(f))
        if s > cap: return None, None
    return s, mxdeg
if __name__ == "__main__":
    for d in range(0, 21):
        worst = 0; worstdeg = 0
        for f in range(1 << d, 1 << (d + 1)):
            s, md = steps_to_1(f)
            assert s is not None
            worst = max(worst, s); worstdeg = max(worstdeg, md - d)
        print(f"deg {d:2d}: all reach 1; max steps {worst}, max degree increase {worstdeg}")
