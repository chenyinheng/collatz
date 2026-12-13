/* 列出 5 ≤ p < N 中 ord_p(2) 形如 3^β 或 2·3^β 的質數（定理 18 不涵蓋的質數）。
   ord_p(2) | 2·3^β ⇔ 2^{2·3^β} ≡ 1 (mod p)；β 取到 3^β > p 即可。 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static uint64_t pw(uint64_t b, uint64_t e, uint64_t m){ uint64_t r=1; b%=m; while(e){ if(e&1) r=(__uint128_t)r*b%m; b=(__uint128_t)b*b%m; e>>=1;} return r; }
int main(int argc,char**argv){
    uint64_t N=atoll(argv[1]); char *comp=calloc(N,1); long cnt=0, tot=0;
    for(uint64_t i=2;i*i<N;i++) if(!comp[i]) for(uint64_t j=i*i;j<N;j+=i) comp[j]=1;
    for(uint64_t p=5;p<N;p++){ if(comp[p]) continue; tot++;
        uint64_t e=2; int ok=0;
        for(int b=0;b<40;b++){ if(pw(2,e,p)==1){ok=1;break;} e*=3; if(e>4*p) { if(pw(2,e,p)==1) ok=1; break; } }
        if(ok){ cnt++; printf("%llu ord=", (unsigned long long)p);
            /* 印出精確的階 */
            uint64_t o=p-1, t=o; for(uint64_t q=2;q*q<=t;q++) if(t%q==0){ while(t%q==0) t/=q; while(o%q==0 && pw(2,o/q,p)==1) o/=q; } if(t>1) while(o%t==0 && pw(2,o/t,p)==1) o/=t;
            printf("%llu\n",(unsigned long long)o); }
    }
    printf("excluded %ld of %ld primes in [5,%llu)\n",cnt,tot,(unsigned long long)N);
}
