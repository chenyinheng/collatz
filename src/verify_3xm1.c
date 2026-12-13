/* 3x−1 映射（Terras 形式 U(x) = x/2 或 (3x−1)/2）：驗證每個 1 ≤ n ≤ 2^E 的軌道會
 * 降到 n 以下，或回到 n（此時要求 n ∈ {1, 5, 17}，即已知循環的最小元）。
 * 只檢查 n mod 2^K ∈ S_K 的 n；其他 n 在第一個 3^{a_j} < 2^j 的 j 處 U^j(n) ≤ 3^{a_j} n / 2^j < n（無門檻）。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){ int E=atoi(argv[1]),K=atoi(argv[2]); uint64_t mod=1ULL<<K;
  uint64_t *S=malloc(8*(mod/16+1024)); uint64_t ns=0;
  for(uint64_t r=0;r<mod;r++){ u128 x=r?r:mod; int a=0,in=1; u128 p3=1,p2=1;
    for(int j=1;j<=K;j++){ if(x&1){x=(3*x-1)/2;a++;p3*=3;} else x/=2; p2*=2; if(p3<p2){in=0;break;} }
    if(in) S[ns++]=r; }
  fprintf(stderr,"|S_%d|=%llu\n",K,(unsigned long long)ns);
  uint64_t blocks=1ULL<<(E-K), checked=0, err=0, cyc=0, maxs=0;
  #pragma omp parallel for schedule(dynamic,256) reduction(+:checked,err,cyc) reduction(max:maxs)
  for(uint64_t t=0;t<=blocks;t++) for(uint64_t i=0;i<ns;i++){ u128 n=(u128)t*mod+S[i];
    if(n<1||n>((u128)1<<E)) continue; checked++;
    u128 x=n; uint64_t s=0;
    for(;;){ x=(x&1)?(3*x-1)/2:x/2; s++;
      if(x<n) break;
      if(x==n){ if(n==1||n==5||n==17) cyc++; else err++; break; }
      if(x>=((u128)1<<125)||s>100000){ err++; break; } }
    if(s>maxs) maxs=s; }
  printf("3x-1: E=%d K=%d checked=%llu cycle-minima-hit=%llu err=%llu maxsteps=%llu\n",E,K,(unsigned long long)checked,(unsigned long long)cyc,(unsigned long long)err,(unsigned long long)maxs);
  return err!=0; }
