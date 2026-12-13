/* 5x+1 (Terras 形式 U(x)=x/2 或 (5x+1)/2) 的所有週期點，奇元素個數 a ≤ AMAX。
   週期字 w（長度 L，含 a 個 1）給出唯一 2-adic 週期點 x_w = c(w)/(2^L - 5^a)，
   c(w) = sum_{i: w_i=1} 5^{(後面的 1 的個數)} 2^{i-1}（i 從 1 起，位置 i 的位元為 w_i）。
   正整數週期點需 2^L > 5^a 且 D=2^L-5^a 整除 c(w)。並且循環乘積恆等式 2^L = prod(5+1/x_i) ≤ 6^a。
   只列舉 w_1 = 1（每個循環都有奇元素，旋轉到奇元素起點）。DFS 以 c mod D 增量計算。
   以 128-bit 算 mod，D < 2^63 需 L ≤ 62。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static int L, A; static uint64_t D; static uint64_t pow5[64], p2mod[64];
static long long nodes, hits;
static int word[64];
/* c(w) 的遞推：從左到右處理，c = sum_{i:w_i=1} 5^{#ones after i} 2^{i-1}.
   改用從右到左：設已決定位置 i+1..L，記 S = sum_{j>i, w_j=1} 5^{#ones after j} 2^{j-1}, r = #ones in i+1..L.
   放 w_i = 1：S += 5^r 2^{i-1}, r++。 */
static void dfs(int i, int r, uint64_t S) { /* 已填 i+1..L；r 個 1 */
    nodes++;
    if (i == 1) { /* w_1 必為 1 */
        if (A - r != 1) return;
        uint64_t s = (uint64_t)(((u128)S + (u128)pow5[r] % D * 1) % D); /* 2^0 = 1 */
        if (s == 0) {
            word[1] = 1; hits++;
            printf("HIT L=%d a=%d word=", L, A);
            for (int j = 1; j <= L; j++) putchar('0'+word[j]);
            putchar('\n');
        }
        return;
    }
    int need = A - r;        /* 還要放的 1 個數（含 w_1） */
    if (need < 1 || need > i) return;
    if (need - 1 < i - 1) { word[i] = 0; dfs(i-1, r, S); }
    if (need - 1 >= 1) {
        word[i] = 1;
        uint64_t add = (uint64_t)(((u128)(pow5[r] % D) * p2mod[i-1]) % D);
        uint64_t ns = S + add; if (ns >= D) ns -= D;
        dfs(i-1, r+1, ns);
    }
}
int main(int argc, char **argv) {
    int amax = atoi(argv[1]);
    pow5[0] = 1; for (int i = 1; i < 28; i++) pow5[i] = pow5[i-1]*5;
    for (A = 1; A <= amax; A++) {
        long long totn = 0, toth = 0;
        for (L = 1; L <= 62; L++) {
            /* 需 5^A < 2^L ≤ 6^A */
            u128 p2 = (u128)1 << L, p6 = 1; for (int k = 0; k < A; k++) p6 *= 6;
            if (!(p2 > pow5[A])) continue;
            if (p2 > p6) break;
            D = (uint64_t)(p2 - pow5[A]);
            p2mod[0] = 1 % D; for (int k = 1; k < 64; k++) p2mod[k] = (uint64_t)(((u128)p2mod[k-1]*2) % D);
            nodes = hits = 0;
            dfs(L, 0, 0);
            fprintf(stderr, "a=%d L=%d D=%llu nodes=%lld hits=%lld\n", A, L, (unsigned long long)D, nodes, hits);
            totn += nodes; toth += hits;
        }
        printf("a=%d done hits=%lld\n", A, toth); fflush(stdout);
    }
}
