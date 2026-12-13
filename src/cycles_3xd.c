/* 找 T_d(n) = n/2 (偶), 3n+d (奇) 的所有循環（起點為 1..X 的正奇數）。
 * 輸出每個循環一行：d min_odd k(奇數步) l(偶數步)
 * 用法：./cycles_3xd d X  */
#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
static u128 step(u128 n, unsigned long d){ return (n&1)? 3*n+d : n>>1; }
#define MAXC 100000
static unsigned long long seen[MAXC]; static int ns=0;
int main(int argc,char**argv){
  unsigned long d=strtoul(argv[1],0,10); unsigned long long X=strtoull(argv[2],0,10);
  for(unsigned long long s=1;s<=X;s+=2){
    u128 a=s,b=s; long long it=0; int ok=1;
    do{ a=step(a,d); b=step(step(b,d),d); if(b>((u128)1<<100)||++it>100000000){ok=0;break;} }while(a!=b);
    if(!ok){ fprintf(stderr,"d=%lu start %llu: no cycle found (diverge?)\n",d,s); continue; }
    /* 走一圈：找最小奇數元素，計數 */
    u128 x=a, mn=~(u128)0; long k=0,l=0;
    do{ if(x&1){k++; if(x<mn)mn=x;} else l++; x=step(x,d);}while(x!=a);
    if(mn>>64){fprintf(stderr,"huge\n");continue;}
    unsigned long long m=(unsigned long long)mn; int dup=0;
    for(int i=0;i<ns;i++) if(seen[i]==m){dup=1;break;}
    if(!dup){ seen[ns++]=m; printf("%lu %llu %ld %ld\n",d,m,k,l); }
  }
  return 0;
}
