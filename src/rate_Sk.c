/* |S_K| 的嚴格下界（3x+1）。DP 狀態 a（奇數步數），合法條件 3^a > 2^j。
   數值：long double，向下捨入（fesetround(FE_DOWNWARD)，編譯時 -frounding-math），只做加法與乘以 2 的冪（精確），
   因此每個計算值 ≤ 真值，最後得到 |S_K| 的嚴格下界。
   （舊版用 128 位元整數 + 右移截斷，會把高 excess 狀態的小計數歸零；那些狀態的後代以 ~2^k 增長，最後損失可觀，
     雖仍是下界但很弱。見 PROGRESS 階段 24。）
   門檻：a_min(j) = floor(j*log_3 2 + 1e-9) + 1；誤差只可能讓門檻偏大（排除合法狀態），不會納入不合法狀態。 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
int main(int argc, char **argv) {
    int K = atoi(argv[1]);
    const long double LOG32 = 0.63092975357145743709952711434276L;
    long double *c = calloc(K + 2, sizeof(long double)), *n = calloc(K + 2, sizeof(long double));
    long long e2 = 0;          /* 真實計數 ≥ 2^{e2} × 計算值 */
    c[0] = 1;
    int lo = 0, hi = 0;
    fesetround(FE_DOWNWARD);
    for (int j = 1; j <= K; j++) {
        int amn = (int)floorl((long double)j * LOG32 + 1e-9L) + 1;
        for (int a = 0; a <= hi + 1; a++) n[a] = 0;
        for (int a = lo; a <= hi; a++) { n[a] += c[a]; n[a + 1] += c[a]; }
        int nlo = amn, nhi = hi + 1;
        for (int a = 0; a < nlo; a++) n[a] = 0;
        long double mx = 0;
        for (int a = nlo; a <= nhi; a++) if (n[a] > mx) mx = n[a];
        if (mx > 0x1p1000L) { for (int a = nlo; a <= nhi; a++) n[a] = ldexpl(n[a], -1000); e2 += 1000; }
        long double *t = c; c = n; n = t; lo = nlo; hi = nhi;
        if (j % 10000 == 0 || j == K) {
            long double s = 0; for (int a = lo; a <= hi; a++) s += c[a];
            fesetround(FE_TONEAREST);
            long double l2 = log2l(s) + e2 - 1e-9L;   /* log2l 誤差遠小於 1e-9 的邊際 */
            printf("K=%d log2|S_K| >= %.9Lf  rate/2 >= %.9Lf\n", j, l2, powl(2.0L, l2 / j) / 2 - 1e-12L);
            fflush(stdout);
            fesetround(FE_DOWNWARD);
        }
    }
}
