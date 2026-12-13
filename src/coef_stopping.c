/* 對所有 2 ≤ n ≤ N 檢查 σ(n) = τ(n)：
 * τ = 第一個 j 使 a_j ≤ A_j（即 3^{a_j} < 2^j），σ = 第一個 j 使 U^j(n) < n。
 * A_j 由 results/A_table.txt 讀入（Python 精確整數算出）。128 位元，值 ≥ 2^125 或 j ≥ 4000 報錯。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int A[4000];
int main(int argc,char**argv){ uint64_t N=strtoull(argv[1],0,10);
  FILE*fp=fopen("results/A_table.txt","r"); for(int j=0;j<4000;j++) if(fscanf(fp,"%d",&A[j])!=1) return 2; fclose(fp);
  uint64_t bad=0, err=0, maxtau=0;
  #pragma omp parallel for schedule(dynamic,65536) reduction(+:bad,err) reduction(max:maxtau)
  for(uint64_t n=2;n<=N;n++){ u128 x=n; int a=0;
    for(int j=1;;j++){ if(x&1){x=(3*x+1)/2;a++;} else x/=2;
      int coef = (a<=A[j]);          /* 3^a < 2^j */
      int desc = (x < n);
      if(desc && !coef){ bad++; break; }           /* 不應發生（σ ≥ τ） */
      if(coef){ if(!desc) bad++; if((uint64_t)j>maxtau) maxtau=j; break; }
      if(x >= ((u128)1<<125) || j>=3999){ err++; break; } } }
  printf("N=%llu bad=%llu err=%llu max_tau=%llu\n",(unsigned long long)N,(unsigned long long)bad,(unsigned long long)err,(unsigned long long)maxtau);
  return (bad||err)?1:0; }
