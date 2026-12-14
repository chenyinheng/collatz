// Result 25 (k >= 5): 5x+1 backward-tree type certificate in C.
// Usage: fivex_tree_cert k c w0_lo h_lo tmax_lo iters
//   c: exponent (used only for the floating-point iteration);
//   w0_lo <= 5^c, h_lo <= 2^{-c}, tmax_lo <= 1 - 16^{-c}: rigorous lower bounds supplied by mpmath (fivex_tree_cert.py).
// Steps: (1) floating-point power iteration for kappa (round to nearest); (2) scale so max kappa <= tmax_lo;
// (3) in FE_DOWNWARD mode, w[a] = w0_lo * h_lo^a (each product rounded down, so a lower bound), and for every
//     (type t, lift j) the period sum S = Σ_{a in [a0, a0+P), a ≡ a0 (4), child live} kappa[child] * w[a] (downward)
//     must satisfy S >= kappa[t]. The factor 1/(1 - 2^{-cP}) >= 1 is dropped (a valid lower bound).
// Children: child(u, a) mod 5^k = ((2^a u - 1) mod 5^{k+1}) / 5.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
static long M, M1, P; static int k;
static int *tidx; static long T;
static double *wa;    // weights indexed by a
static long *pw;      // 2^a mod M1
static void sweep(const double *kap, double *out, int check, double *minmargin) {
  // out[t] = min over lifts of the period sum; with check: verify against kap
  for (long t = 0, ti = 0; t < M; t++) {
    if (t % 5 == 0) continue;
    double best = INFINITY;
    for (int j = 0; j < 5; j++) {
      long u = t + j * M; int a0 = 1;
      while ((pw[a0] * u) % 5 != 1) a0++;
      double s = 0;
      for (long a = a0; a < a0 + P; a += 4) {
        long v = (pw[a] * u - 1) % M1; long ch = (v / 5) % M;
        if (ch % 5 == 0) continue;
        s += kap[tidx[ch]] * wa[a];
      }
      if (check) { double mg = s - kap[ti]; if (mg <= 0) { printf("FAIL t=%ld j=%d margin=%g\n", t, j, mg); exit(1); }
                   if (mg < *minmargin) *minmargin = mg; }
      if (s < best) best = s;
    }
    out[ti++] = best;
  }
}
int main(int argc, char **argv) {
  k = atoi(argv[1]); double c = atof(argv[2]); double w0 = atof(argv[3]), h = atof(argv[4]), tmax = atof(argv[5]);
  int iters = atoi(argv[6]);
  M = 1; for (int i = 0; i < k; i++) M *= 5; M1 = 5 * M; P = 4 * M;
  tidx = malloc(sizeof(int) * M); T = 0;
  for (long t = 0; t < M; t++) tidx[t] = (t % 5) ? (int)T++ : -1;
  pw = malloc(sizeof(long) * (P + 8)); pw[0] = 1; for (long a = 1; a < P + 8; a++) pw[a] = pw[a-1] * 2 % M1;
  wa = malloc(sizeof(double) * (P + 8));
  // (1) floating-point iteration with exact-ish weights (5/2^a)^c / (1 - 2^{-cP})
  for (long a = 0; a < P + 8; a++) wa[a] = exp(c * (log(5.0) - a * log(2.0))) / (1 - exp(-c * P * log(2.0)));
  double *kap = malloc(sizeof(double) * T), *nk = malloc(sizeof(double) * T);
  for (long i = 0; i < T; i++) kap[i] = 1;
  double lam = 0;
  for (int it = 0; it < iters; it++) {
    sweep(kap, nk, 0, NULL);
    double mx = 0; lam = INFINITY;
    for (long i = 0; i < T; i++) { double r = nk[i] / kap[i]; if (r < lam) lam = r; if (nk[i] > mx) mx = nk[i]; }
    for (long i = 0; i < T; i++) kap[i] = nk[i] / mx;
    if (it % 20 == 0 || it == iters - 1) { printf("iter %d growth %.6f\n", it, lam); fflush(stdout); }
  }
  // (2) scale: kap[i] * s with s = tmax*(1-1e-9) (computed downward, so max kappa <= tmax)
  fesetround(FE_DOWNWARD);
  double s = tmax * (1 - 1e-9), mk = 0;
  for (long i = 0; i < T; i++) { kap[i] = kap[i] * s; if (kap[i] > mk) mk = kap[i]; }
  if (!(mk <= tmax)) { printf("FAIL max kappa\n"); return 1; }
  // (3) rigorous lower weights
  wa[0] = w0; for (long a = 1; a < P + 8; a++) wa[a] = wa[a-1] * h;
  double minmargin = INFINITY;
  sweep(kap, nk, 1, &minmargin);
  fesetround(FE_TONEAREST);
  printf("CERTIFIED k=%d c=%.6f: %ld types x 5 lifts, min margin %.3e, max kappa %.12f <= %.12f; kappa(19) >= %.6f\n",
         k, c, T, minmargin, mk, tmax, kap[tidx[19 % M]]);
  return 0;
}
