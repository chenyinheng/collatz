// Result 25 numeric comparison (not part of the proof).
// count live nodes <= X in the 5x+1 backward tree of 19 (nodes are allowed up to CAP*X so that smaller descendants are found)
#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){ double Xd=atof(argv[1]); unsigned long long X=(unsigned long long)Xd; u128 CAP=(u128)X*1000;
  size_t cap=1<<26; unsigned long long *st=malloc(cap*8); size_t sp=0; st[sp++]=19; unsigned long long cnt=0;
  int checkpoints=0;
  while(sp){ unsigned long long m=st[--sp]; if(m<=X) cnt++;
    u128 p=(u128)2*m; for(int a=1;p<=CAP*5;a++,p*=2){ if(p%5==1){ u128 ch=(p-1)/5; if(ch%5 && ch<=CAP){ if(sp>=cap){cap*=2;st=realloc(st,cap*8);} st[sp++]=(unsigned long long)ch; } } } }
  printf("X=%.3g live<=X: %llu  log/logX=%.4f\n",Xd,cnt,__builtin_log((double)cnt)/__builtin_log(Xd)); }
