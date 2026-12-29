// Independent verifier for Erdős #414 frontier merge claim.
// Deliberately different from solver.c:
//  - segmented factorisation with primes <= 2,000,000 (solver: 1,000,000)
//  - remainder primality by plain Sinclair-base Miller-Rabin with __int128
//    modular multiplication (solver: Baillie-PSW in Montgomery arithmetic)
//  - walkers kept sorted; smallest advanced; merge iff new head equals
//    another current head.
// Usage: verifier N Hcap expected_final_merge
// Exit 0 and prints PASS iff frontier walkers merge at expected value
// within height cap. Exit 3 if not merged within cap, 1 on mismatch.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){
  return (uint64_t)((unsigned __int128)a*b%m);
}
static uint64_t powmod(uint64_t a,uint64_t d,uint64_t m){
  uint64_t r=1;
  while(d){ if(d&1) r=mulmod(r,a,m); a=mulmod(a,a,m); d>>=1; }
  return r;
}
static int is_prime_sinclair(uint64_t n){
  if(n<2) return 0;
  static const uint64_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%small[i]==0) return n==small[i]; }
  uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  static const uint64_t bases[]={2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL};
  for(int i=0;i<7;i++){
    uint64_t a=bases[i]%n; if(!a) continue;
    uint64_t x=powmod(a,d,n);
    if(x==1||x==n-1) continue;
    int comp=1;
    for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){comp=0;break;} }
    if(comp) return 0;
  }
  return 1;
}
static uint64_t isqrt64(uint64_t n){
  uint64_t r=(uint64_t)sqrtl((long double)n);
  while((unsigned __int128)(r+1)*(r+1)<=n) r++;
  while((unsigned __int128)r*r>n) r--;
  return r;
}
static uint32_t *primes; static int nprimes;
static void sieve(int lim){
  char *comp=calloc(lim+1,1);
  primes=malloc(sizeof(uint32_t)*200000);
  for(int i=2;i<=lim;i++) if(!comp[i]){
    primes[nprimes++]=i;
    if((int64_t)i*i<=lim) for(int j=i*i;j<=lim;j+=i) comp[j]=1;
  }
  free(comp);
}
// tau for interval [A,A+B) into tau_out; rem workspace.
static void tau_interval(uint64_t A,uint64_t B,uint64_t*rem,uint32_t*tau){
  for(uint64_t j=0;j<B;j++){ rem[j]=A+j; tau[j]=1; }
  for(int i=0;i<nprimes;i++){
    uint64_t p=primes[i];
    uint64_t start=(A+p-1)/p*p;
    for(uint64_t x=start;x<A+B;x+=p){
      uint64_t j=x-A; int e=0; uint64_t v=rem[j];
      while(v%p==0){ v/=p; e++; }
      rem[j]=v; tau[j]*=(e+1);
    }
  }
}
// Classify remainder on demand (prime factors >2e6, at most two for n<8e18).
static uint32_t tau_at(uint64_t*rem,uint32_t*tau,uint64_t j){
  uint64_t r=rem[j]; uint32_t t=tau[j];
  if(r==1) return t;
  uint64_t s=isqrt64(r);
  if(s*s==r) return t*3;
  if(is_prime_sinclair(r)) return t*2;
  return t*4;
}
static int cmp_u64(const void*a,const void*b){
  uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b; return (x>y)-(x<y);
}
#define MAXW 512
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: verifier N Hcap expected_final_merge\n"); return 2; }
  uint64_t N=strtoull(argv[1],NULL,10);
  uint64_t Hcap=strtoull(argv[2],NULL,10);
  uint64_t expected=strtoull(argv[3],NULL,10);
  sieve(2000000);
  // frontier from window 200000 (tau<=64512 for n<1e17, see tau_max.py)
  uint64_t W=200000;
  uint64_t *rem=malloc(sizeof(uint64_t)*2000000);
  uint32_t *tau=malloc(sizeof(uint32_t)*2000000);
  tau_interval(N-W,W,rem,tau);
  uint64_t heads[MAXW]; int nw=0;
  for(uint64_t j=0;j<W;j++){
    uint64_t m=N-W+j;
    uint32_t tj=tau_at(rem,tau,j);
    if(m+tj>=N){
      uint64_t f=m+tj; int dup=0;
      for(int i=0;i<nw;i++) if(heads[i]==f) dup=1;
      if(!dup){ if(nw>=MAXW) return 1; heads[nw++]=f; }
    }
  }
  qsort(heads,nw,sizeof(uint64_t),cmp_u64);
  printf("VERIFIER N=%llu frontier=%d\n",(unsigned long long)N,nw);
  for(int i=0;i<nw;i++) printf("F %llu\n",(unsigned long long)heads[i]);
  uint64_t steps=0, final_merge=0;
  uint64_t B=2000000;
  for(uint64_t A=N; A<N+Hcap && nw>1; A+=B){
    tau_interval(A,B,rem,tau);
    while(nw>1){
      // heads sorted; smallest is heads[0]
      uint64_t h=heads[0];
      if(h>=A+B) break;
      uint64_t nh=h+tau_at(rem,tau,h-A); steps++;
      // remove heads[0]
      memmove(heads,heads+1,sizeof(uint64_t)*(nw-1)); nw--;
      int merged=0;
      for(int i=0;i<nw;i++) if(heads[i]==nh) merged=1;
      if(merged){
        final_merge=nh;
        printf("MERGE value=%llu steps=%llu walkers=%d\n",
          (unsigned long long)nh,(unsigned long long)steps,nw);
      }else{
        // insert nh sorted
        int pos=nw;
        while(pos>0 && heads[pos-1]>nh){ heads[pos]=heads[pos-1]; pos--; }
        heads[pos]=nh; nw++;
      }
    }
  }
  if(nw!=1){ printf("FAIL not merged within cap walkers=%d steps=%llu\n",nw,(unsigned long long)steps); return 3; }
  printf("VERIFIER final_merge=%llu steps=%llu expected=%llu\n",
    (unsigned long long)final_merge,(unsigned long long)steps,(unsigned long long)expected);
  if(final_merge!=expected){ printf("FAIL final merge mismatch\n"); return 1; }
  printf("PASS\n");
  return 0;
}
