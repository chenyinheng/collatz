/* F2[x] 類比 T(f)=f/x 或 (x+1)f+1：每個次數 d 的最大步數（窮舉），與達到者。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){ int D=atoi(argv[1]);
  for(int d=0; d<=D; d++){ uint64_t best=0, arg=0;
    #pragma omp parallel
    { uint64_t lb=0, la=0;
      #pragma omp for schedule(static)
      for(uint64_t f=1ULL<<d; f< (2ULL<<d); f++){ uint64_t x=f, s=0;
        while(x!=1){ x = (x&1)? ((x<<1)^x^1) : x>>1; s++; }
        if(s>lb){lb=s;la=f;} }
      #pragma omp critical
      { if(lb>best||(lb==best&&la<arg)){best=lb;arg=la;} } }
    printf("%d %llu %llx\n", d,(unsigned long long)best,(unsigned long long)arg); fflush(stdout); }
}
