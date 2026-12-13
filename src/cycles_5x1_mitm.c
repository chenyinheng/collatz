/* 5x+1 週期字搜尋的 meet-in-the-middle 版本（與 cycles_5x1.c 同樣的條件）。
   字 w_1..w_L，w_1=1，a 個 1，5^a < 2^L ≤ 6^a，D = 2^L − 5^a。
   c(w) = Σ_{i: w_i=1} 2^{i−1} 5^{(i 之後的 1 個數)}。
   分割：左 = 位置 1..m，右 = m+1..L，r_R = 右邊的 1 個數。
   c(w) = 5^{r_R}·CL + 2^m·CR，其中 CL = Σ_{左 i} 2^{i−1}5^{(左邊 i 之後的 1)}，CR = Σ_{右 j} 2^{j−m−1}5^{(j 之後的 1)}。
   條件 c ≡ 0 (mod D)：5^{r_R}CL ≡ −2^m CR (mod D)。對每個 r_R 排序左表，逐一查右表。
   每次命中輸出整個字，再由獨立程式（Python）重新驗證。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
typedef struct { uint64_t key; uint64_t bits; } ent;
static uint64_t D;
static uint64_t mulm(uint64_t x, uint64_t y){ return (uint64_t)(((u128)x*y)%D); }
static int cmp(const void*a,const void*b){ uint64_t x=((ent*)a)->key,y=((ent*)b)->key; return x<y?-1:x>y; }
static ent *buf; static long long nb;
/* 產生 n 個位置、恰 r 個 1 的所有字（位元 0..n-1 對應位置 1..n），回傳 C = Σ 2^{p} 5^{(p 之後的 1 個數)} mod D */
static void gen(int n, int r, int first_one, uint64_t mult) {
    /* 從最後一個位置往前：維持 cur 與已放 1 數 */
    /* 迭代所有 r-子集：用 Gosper's hack */
    if (r > n || r < 0) return;
    if (r == 0) { if (first_one) return; buf[nb].key = 0; buf[nb].bits = 0; nb++; return; }
    uint64_t s = (r==64)?~0ULL:((1ULL<<r)-1), lim = 1ULL<<n;
    uint64_t p2[64], p5[64]; p2[0]=1%D; for(int i=1;i<64;i++) p2[i]=mulm(p2[i-1],2);
    p5[0]=1%D; for(int i=1;i<64;i++) p5[i]=mulm(p5[i-1],5);
    while (s < lim) {
        if (!first_one || (s & 1)) {
            uint64_t c = 0; int after = 0;
            for (int p = n-1; p >= 0; p--) if (s>>p & 1) { c = (c + mulm(p2[p], p5[after])) % D; after++; }
            buf[nb].key = mulm(c, mult); buf[nb].bits = s; nb++;
        }
        uint64_t t = s & -s, u = s + t; s = (((u ^ s) >> 2) / t) | u;
    }
}
static long long binom(int n,int k){ if(k<0||k>n) return 0; long long r=1; for(int i=1;i<=k;i++) r=r*(n-k+i)/i; return r; }
int main(int argc, char**argv){
    int amin=atoi(argv[1]), amax=atoi(argv[2]);
    for (int a=amin; a<=amax; a++) {
        u128 p5a=1, p6a=1; for(int i=0;i<a;i++){p5a*=5;p6a*=6;}
        long long hits=0;
        for (int L=1; L<=63; L++) {
            u128 p2=(u128)1<<L;
            if (!(p2>p5a)) continue;
            if (p2>p6a) break;
            if (L>62) { printf("L>62 needed at a=%d, abort\n",a); return 1; }
            D=(uint64_t)(p2-p5a);
            int m=L/2, nR=L-m;
            uint64_t negm = (D - mulm(1, 1)) ; (void)negm;
            uint64_t two_m = 1%D; for(int i=0;i<m;i++) two_m=mulm(two_m,2);
            for (int rR=0; rR<=a-1 && rR<=nR; rR++) {
                int rL=a-rR; if (rL>m || rL<1) continue;
                uint64_t f5=1%D; for(int i=0;i<rR;i++) f5=mulm(f5,5);
                long long nl=binom(m,rL), nr=binom(nR,rR);
                buf=malloc(sizeof(ent)*(nl+1)); nb=0;
                gen(m, rL, 1, f5);
                long long nL=nb; ent*left=buf; qsort(left,nL,sizeof(ent),cmp);
                buf=malloc(sizeof(ent)*(nr+1)); nb=0;
                gen(nR, rR, 0, (D - two_m)%D);  /* key = −2^m CR */
                for (long long j=0;j<nb;j++){
                    uint64_t k=buf[j].key; long long lo=0,hi=nL;
                    while(lo<hi){ long long md=(lo+hi)/2; if(left[md].key<k) lo=md+1; else hi=md; }
                    for(long long t=lo;t<nL&&left[t].key==k;t++){
                        hits++; printf("HIT L=%d a=%d word=",L,a);
                        for(int p=0;p<m;p++) putchar('0'+(int)(left[t].bits>>p&1));
                        for(int p=0;p<nR;p++) putchar('0'+(int)(buf[j].bits>>p&1));
                        putchar('\n');
                    }
                }
                free(left); free(buf);
            }
        }
        printf("a=%d done hits=%lld\n",a,hits); fflush(stdout);
    }
}
