/* 篩法版：對 n ≤ N 且 n mod 2^K ∈ S_K，檢查 σ(n) = τ(n)（同 coef_stopping.c 的判斷）。
 * 其他 n：若 n > B(K) 由結果 2 引理 4 得 σ = τ ≤ K；n ≤ B(K) 由 coef_stopping 全檢涵蓋。
 * 同時這也驗證了每個 2 ≤ n ≤ N 都會下降（因此到達 1）。用法：./coef_sieve N K */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int A[4000];
int main(int argc,char**argv){ uint64_t N=strtoull(argv[1],0,10); int K=atoi(argv[2]);
  FILE*fp=fopen("results/A_table.txt","r"); for(int j=0;j<4000;j++) if(fscanf(fp,"%d",&A[j])!=1) return 2; fclose(fp);
  uint64_t mod=1ULL<<K; uint64_t *S=malloc(8*mod/32+8*1024); uint64_t ns=0;
  for(uint64_t r=0;r<mod;r++){ u128 x=r?r:mod; int a=0,in=1;
    for(int j=1;j<=K;j++){ if(x&1){x=(3*x+1)/2;a++;} else x/=2; if(a<=A[j]){in=0;break;} }
    if(in) S[ns++]=r; }
  fprintf(stderr,"|S_%d|=%llu\n",K,(unsigned long long)ns);
  uint64_t bad=0,err=0,maxtau=0,checked=0; uint64_t blocks=N/mod+1;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:bad,err,checked) reduction(max:maxtau)
  for(uint64_t t=0;t<blocks;t++) for(uint64_t i=0;i<ns;i++){ u128 n=(u128)t*mod+S[i]; if(n<2||n>N) continue;
    u128 x=n; int a=0; checked++;
    for(int j=1;;j++){ if(x&1){x=(3*x+1)/2;a++;} else x/=2;
      int coef=(a<=A[j]), desc=(x<n);
      if(desc&&!coef){bad++;break;}
      if(coef){ if(!desc) bad++; if((uint64_t)j>maxtau) maxtau=j; break; }
      if(x>=((u128)1<<125)||j>=3999){err++;break;} } }
  printf("N=%llu K=%d checked=%llu bad=%llu err=%llu max_tau=%llu\n",(unsigned long long)N,K,(unsigned long long)checked,(unsigned long long)bad,(unsigned long long)err,(unsigned long long)maxtau);
  return (bad||err)?1:0; }
