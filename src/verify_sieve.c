/* 驗證所有 n ≤ 2^E 在 Terras 映射 U 下會降到 n 以下（2 ≤ n）。
 * 只檢查 n mod 2^K ∈ S_K 的 n（其他 n > B(K) 由結果 2 引理 4 保證在 K 步內下降）。
 * S_K 由同一程式以 parity vector 定義重新計算。U 以 128-bit 運算，若值 ≥ 2^125 則報錯。
 * 用法：./verify_sieve E K   輸出：檢查數、最大步數、失敗數。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc, char **argv) {
  int E = atoi(argv[1]), K = atoi(argv[2]);
  uint64_t mod = 1ULL << K;
  uint64_t *S = malloc(sizeof(uint64_t) * mod); uint64_t ns = 0;
  for (uint64_t r = 0; r < mod; r++) {          /* r=0 視同 2^K（同一 parity vector） */
    u128 x = r ? r : mod; int a = 0, inS = 1; u128 p3 = 1; u128 p2 = 1;
    for (int j = 1; j <= K; j++) {
      if (x & 1) { x = (3 * x + 1) / 2; a++; p3 *= 3; } else x /= 2;
      p2 *= 2;
      if (p3 < p2) { inS = 0; break; }
    }
    if (inS) S[ns++] = r;
  }
  fprintf(stderr, "|S_%d| = %llu\n", K, (unsigned long long)ns);
  uint64_t blocks = 1ULL << (E - K);           /* n = t*2^K + r, t < blocks, 加上 n = 2^E 本身 */
  uint64_t checked = 0, fails = 0, maxsteps = 0;
  const u128 LIM = (u128)1 << 125;
  #pragma omp parallel for schedule(dynamic, 256) reduction(+:checked, fails) reduction(max:maxsteps)
  for (uint64_t t = 0; t <= blocks; t++) {
    for (uint64_t i = 0; i < ns; i++) {
      u128 n = (u128)t * mod + S[i];
      if (n < 2 || n > ((u128)1 << E)) continue;
      u128 x = n; uint64_t s = 0;
      while (x >= n) {
        x = (x & 1) ? (3 * x + 1) / 2 : x / 2; s++;
        if (x >= LIM || s > 100000) { fails++; break; }
      }
      checked++; if (s > maxsteps) maxsteps = s;
    }
  }
  printf("E=%d K=%d |S_K|=%llu checked=%llu maxsteps=%llu fails=%llu\n", E, K,
         (unsigned long long)ns, (unsigned long long)checked, (unsigned long long)maxsteps, (unsigned long long)fails);
  return fails != 0;
}
