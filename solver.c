// Erdős #414 frontier merge solver.
// h(n)=n+tau(n). Frontier F_N = {h(m): m<N<=h(m)} deduplicated.
// Advance smallest walker; landing on another head merges.
// Tau in blocks above N: segmented partial factorisation by primes<=1e6,
// remainder classified as 1 / prime / prime-square / product of two primes
// (valid since remainder prime factors >1e6 and n<1e18, so at most two).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t mod){
  return (uint64_t)((unsigned __int128)a*b%mod);
}
static uint64_t powmod(uint64_t a,uint64_t d,uint64_t mod){
  uint64_t r=1%mod;
  while(d){ if(d&1) r=mulmod(r,a,mod); a=mulmod(a,a,mod); d>>=1; }
  return r;
}
// Deterministic for 64-bit (Sinclair bases).
static int is_prime64(uint64_t n){
  if(n<2) return 0;
  static const uint64_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ uint64_t p=small[i]; if(n%p==0) return n==p; }
  uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  static const uint64_t bases[]={2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL};
  for(int i=0;i<7;i++){
    uint64_t a=bases[i]%n; if(a==0) continue;
    uint64_t x=powmod(a,d,n);
    if(x==1||x==n-1) continue;
    int comp=1;
    for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){comp=0;break;} }
    if(comp) return 0;
  }
  return 1;
}

// Montgomery multiplication MR (deterministic Sinclair bases).
// REDC cast is safe for mod<2^63; here mod<1.1e17.
typedef struct { uint64_t mod, inv, r2, one; } Mont;
static uint64_t mont_redc(const Mont*M, unsigned __int128 T){
  uint64_t m=(uint64_t)T * M->inv;
  unsigned __int128 t=(T + (unsigned __int128)m*M->mod)>>64;
  uint64_t r=(uint64_t)t;
  if(r>=M->mod) r-=M->mod;
  return r;
}
static uint64_t mont_mul(const Mont*M,uint64_t a,uint64_t b){
  return mont_redc(M,(unsigned __int128)a*b);
}
static int is_prime_mont(uint64_t n){
  if(n<2) return 0;
  static const uint64_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ uint64_t p=small[i]; if(n%p==0) return n==p; }
  Mont M; M.mod=n;
  uint64_t inv=1;
  for(int i=0;i<6;i++) inv=inv*(2-n*inv);
  M.inv=0-inv;
  unsigned __int128 rr=1;
  for(int i=0;i<128;i++){ rr<<=1; if(rr>=((unsigned __int128)n<<64)) rr%=n; }
  M.r2=(uint64_t)(rr%n);
  M.one=mont_redc(&M,M.r2); // R mod n
  uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  static const uint64_t bases[]={2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL};
  uint64_t minus_one=n-M.one;
  for(int i=0;i<7;i++){
    uint64_t a=bases[i]%n; if(a==0) continue;
    uint64_t base=mont_redc(&M,(unsigned __int128)a*M.r2);
    uint64_t x=M.one; uint64_t dd=d;
    while(dd){ if(dd&1) x=mont_mul(&M,x,base); base=mont_mul(&M,base,base); dd>>=1; }
    if(x==M.one||x==minus_one) continue;
    int comp=1;
    for(int k=1;k<s;k++){ x=mont_mul(&M,x,x); if(x==minus_one){comp=0;break;} }
    if(comp) return 0;
  }
  return 1;
}
static uint64_t isqrt64(uint64_t n);
// Baillie-PSW: strong MR base 2 + strong Lucas test.
// No BPSW pseudoprime <2^64 (Sorenson-Webster exhaustive verification).
static int jacobi_ll(int64_t a, uint64_t n){
  // Jacobi (a/n), n odd positive
  int64_t aa=a;
  int result=1;
  uint64_t nn=n;
  int64_t amod = (int64_t)(aa % (int64_t)nn); // nn<2^63 here
  if(amod<0) amod+=nn;
  uint64_t x=(uint64_t)amod;
  while(x!=0){
    while((x&1)==0){
      x>>=1;
      uint64_t nmod8=nn&7;
      if(nmod8==3||nmod8==5) result=-result;
    }
    // swap x and nn
    uint64_t tmp=x; x=nn; nn=tmp;
    if((x&3)==3 && (nn&3)==3) result=-result;
    x%=nn;
  }
  return nn==1?result:0;
}
static uint64_t mont_add(uint64_t a,uint64_t b,uint64_t mod){
  uint64_t r=a+b; if(r>=mod) r-=mod; return r;
}
static uint64_t mont_sub(uint64_t a,uint64_t b,uint64_t mod){
  return a>=b?a-b:a+mod-b;
}
static int is_prime_bpsw(uint64_t n){
  if(n<2) return 0;
  static const uint64_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ uint64_t p=small[i]; if(n%p==0) return n==p; }
  uint64_t sq=isqrt64(n); if(sq*sq==n) return 0;
  Mont M; M.mod=n;
  uint64_t inv=1; for(int i=0;i<6;i++) inv=inv*(2-n*inv);
  M.inv=0-inv;
  unsigned __int128 rr=1;
  for(int i=0;i<128;i++){ rr<<=1; if(rr>=((unsigned __int128)n<<64)) rr%=n; }
  M.r2=(uint64_t)(rr%n);
  M.one=mont_redc(&M,M.r2);
  uint64_t minus_one=n-M.one;
  // strong MR base 2
  {
    uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
    uint64_t base=mont_redc(&M,(unsigned __int128)2*M.r2);
    uint64_t x=M.one; uint64_t dd=d;
    while(dd){ if(dd&1) x=mont_mul(&M,x,base); base=mont_mul(&M,base,base); dd>>=1; }
    if(x!=M.one && x!=minus_one){
      int comp=1;
      for(int k=1;k<s;k++){ x=mont_mul(&M,x,x); if(x==minus_one){comp=0;break;} }
      if(comp) return 0;
    }
  }
  // strong Lucas
  int64_t D=5;
  while(1){
    int j=jacobi_ll(D,n);
    if(j==-1) break;
    if(j==0) return 0; // |D|<n here
    D = D>0 ? -(D+2) : -(D-2);
    if(D>1000000||D<-1000000) return is_prime_mont(n); // fallback, should not happen
  }
  int64_t Qll=(1-D)/4;
  uint64_t Dmod = D>=0?(uint64_t)D:n-(uint64_t)(-D);
  uint64_t Qmod = Qll>=0?(uint64_t)Qll:n-(uint64_t)(-Qll);
  // Montgomery forms
  uint64_t Dm=mont_redc(&M,(unsigned __int128)Dmod*M.r2);
  uint64_t Qm=mont_redc(&M,(unsigned __int128)Qmod*M.r2);
  uint64_t inv2m=mont_redc(&M,(unsigned __int128)((n+1)/2)*M.r2);
  uint64_t d=n+1; int s=0; while(!(d&1)){d>>=1;s++;}
  // Lucas ladder for (U_d,V_d,Q^d), P=1; start k=1: U=1,V=1,Qk=Q
  uint64_t U=M.one, V=M.one, Qk=Qm;
  int bits=63-__builtin_clzll(d);
  for(int i=bits-1;i>=0;i--){
    // double k -> 2k
    uint64_t U2=mont_mul(&M,U,V);
    uint64_t V2=mont_sub(mont_mul(&M,V,V), mont_add(Qk,Qk,n), n);
    uint64_t Qk2=mont_mul(&M,Qk,Qk);
    U=U2; V=V2; Qk=Qk2;
    if((d>>i)&1ULL){
      // increment k -> k+1 (P=1)
      uint64_t U1=mont_mul(&M, mont_add(U,V,n), inv2m);
      uint64_t V1=mont_mul(&M, mont_add(mont_mul(&M,Dm,U), V, n), inv2m);
      U=U1; V=V1; Qk=mont_mul(&M,Qk,Qm);
    }
  }
  if(U==0||V==0) return 1;
  for(int r=1;r<s;r++){
    V=mont_sub(mont_mul(&M,V,V), mont_add(Qk,Qk,n), n);
    Qk=mont_mul(&M,Qk,Qk);
    if(V==0) return 1;
  }
  return 0;
}
static uint64_t isqrt64(uint64_t n){
  uint64_t r=(uint64_t)sqrtl((long double)n);
  while((unsigned __int128)(r+1)*(r+1)<=n) r++;
  while((unsigned __int128)r*r>n) r--;
  return r;
}
// tau via trial division to 1e6 + remainder classification. n<1e18.
static uint32_t *primes=NULL; static int nprimes=0;
static void sieve_primes(int lim){
  char *comp=calloc(lim+1,1);
  primes=malloc(sizeof(uint32_t)*80000);
  for(int i=2;i<=lim;i++) if(!comp[i]){
    primes[nprimes++]=i;
    if((int64_t)i*i<=lim) for(int j=i*i;j<=lim;j+=i) comp[j]=1;
  }
  free(comp);
}
static uint32_t tau_exact(uint64_t n){
  uint64_t m=n; uint32_t tau=1;
  for(int i=0;i<nprimes;i++){
    uint64_t p=primes[i];
    if(p*p>m) break;
    if(m%p==0){ int e=0; while(m%p==0){m/=p;e++;} tau*=e+1; }
  }
  if(m==1) return tau;
  // If loop broke because p*p>m, m is prime.
  // If loop exhausted primes<=1e6, m's prime factors >1e6, at most two (n<1e18).
  uint64_t r=isqrt64(m);
  if(r*r==m && is_prime64(r)) return tau*3;
  if(is_prime64(m)) return tau*2;
  return tau*4;
}


// Multiplier for remainder r whose prime factors are all >1e6 (r<1e18):
// 1 if r=1, 3 if r=p^2, 2 if r prime, 4 if r=pq distinct.
static uint32_t classify_rem(uint64_t r){
  if(r==1) return 1;
  // square filter
  uint64_t m16=r&15;
  if(m16==0||m16==1||m16==4||m16==9){
    uint64_t m3=r%3, m5=r%5, m7=r%7, m11=r%11;
    if((m3==0||m3==1)&&(m5==0||m5==1||m5==4)&&(m7==0||m7==1||m7==2||m7==4)
       &&(m11==0||m11==1||m11==3||m11==4||m11==5||m11==9)){
      uint64_t s=isqrt64(r);
      if(s*s==r) return 3;
    }
  }
  if(r<1000006000009ULL) return 2; // <1000003^2, composite impossible
  return is_prime_bpsw(r)?2:4;
}
#define MAXW 512
static uint64_t heads[MAXW]; static int nw=0;
static uint64_t steps=0;
static uint64_t merge_vals[MAXW]; static int nmerges=0;

static int cmp_u64(const void*a,const void*b){
  uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b; return (x>y)-(x<y);
}

int main(int argc,char**argv){
  if(argc>1 && strcmp(argv[1],"selftest")==0){
    uint64_t tests[]={2,3,4,561,1105,2047,3215031751ULL,3825123056546413051ULL,
      1000003ULL,1000006000009ULL,1000036000099ULL,999999999999999989ULL,
      100000000000000003ULL,2305843009213693951ULL,18446744073709551557ULL};
    for(unsigned i=0;i<sizeof(tests)/sizeof(tests[0]);i++){
      int a=is_prime64(tests[i]), b=is_prime_mont(tests[i]);
      printf("%llu plain=%d mont=%d %s\n",(unsigned long long)tests[i],a,b,a==b?"OK":"MISMATCH");
      if(a!=b) return 1;
    }
    uint64_t x=88172645463325252ULL;
    for(int i=0;i<200000;i++){
      x^=x<<13; x^=x>>7; x^=x<<17;
      uint64_t n=(x%100000000000000000ULL)|1;
      if(is_prime64(n)!=is_prime_mont(n)||is_prime64(n)!=is_prime_bpsw(n)){ printf("MISMATCH %llu\n",(unsigned long long)n); return 1; }
    }
    printf("SELFTEST PASS\n"); return 0;
  }
  if(argc<4){ fprintf(stderr,"usage: solver N Hcap blocksize [checkpointfile]\n"); return 2; }
  uint64_t N=strtoull(argv[1],NULL,10);
  uint64_t Hcap=strtoull(argv[2],NULL,10);
  uint64_t B=strtoull(argv[3],NULL,10);
  const char* ckpt = argc>4?argv[4]:NULL;
  int resume = argc>5 && strcmp(argv[5],"resume")==0;
  sieve_primes(1000000);
  fprintf(stderr,"primes=%d\n",nprimes);
  uint64_t resume_block=0;
  if(resume && ckpt){
    FILE*f=fopen(ckpt,"r");
    if(!f){ fprintf(stderr,"resume checkpoint not found\n"); return 1; }
    char key[64]; unsigned long long val;
    while(fscanf(f,"%63s %llu",key,&val)==2){
      if(strcmp(key,"N")==0 && val!=N){ fprintf(stderr,"checkpoint N mismatch\n"); return 1; }
      else if(strcmp(key,"next_block")==0) resume_block=val;
      else if(strcmp(key,"steps")==0) steps=val;
      else if(strcmp(key,"head")==0) heads[nw++]=val;
      else if(strcmp(key,"merge")==0) merge_vals[nmerges++]=val;
    }
    fclose(f);
    printf("RESUMED N=%llu next_block=%llu steps=%llu walkers=%d merges=%d\n",
      (unsigned long long)N,(unsigned long long)resume_block,
      (unsigned long long)steps,nw,nmerges);
    fflush(stdout);
  }else{
  // frontier: window 200000 below N (tau bound verified separately <200000)
  uint64_t W=200000;
  uint64_t raw[MAXW]; int nraw=0; uint32_t maxtau=0;
  {
    uint64_t A=N-W;
    uint64_t *rem=malloc(sizeof(uint64_t)*W);
    uint32_t *tau=malloc(sizeof(uint32_t)*W);
    for(uint64_t j=0;j<W;j++){ rem[j]=A+j; tau[j]=1; }
    for(int i=0;i<nprimes;i++){
      uint64_t p=primes[i];
      uint64_t start=(A+p-1)/p*p;
      for(uint64_t x=start;x<A+W;x+=p){
        uint64_t j=x-A; int e=0; uint64_t v=rem[j];
        while(v%p==0){ v/=p; e++; }
        rem[j]=v; tau[j]*=(e+1);
      }
    }
    for(uint64_t j=0;j<W;j++){
      uint64_t m=A+j; uint64_t r=rem[j]; uint32_t t=tau[j];
      t*=classify_rem(r);
      if(t>maxtau) maxtau=t;
      if(m+t>=N){ if(nraw>=MAXW){fprintf(stderr,"frontier overflow\n");return 1;} raw[nraw++]=m+t; }
    }
    free(rem); free(tau);
  }
  qsort(raw,nraw,sizeof(uint64_t),cmp_u64);
  for(int i=0;i<nraw;i++) if(i==0||raw[i]!=raw[i-1]) heads[nw++]=raw[i];
  printf("N=%llu frontier_raw=%d frontier=%d maxtau_window=%u\n",
    (unsigned long long)N,nraw,nw,maxtau);
  for(int i=0;i<nw;i++) printf("F %llu\n",(unsigned long long)heads[i]);
  fflush(stdout);
  }
  if(nw==1){ printf("MERGED steps=0 value=%llu\n",(unsigned long long)heads[0]); return 0; }

  uint64_t *rem=malloc(sizeof(uint64_t)*B);
  uint32_t *tau=malloc(sizeof(uint32_t)*B);
  if(!rem||!tau){fprintf(stderr,"alloc fail\n");return 1;}
  uint64_t block_start=resume_block?resume_block:N;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  while(block_start < N+Hcap){
    uint64_t A=block_start;
    for(uint64_t j=0;j<B;j++){ rem[j]=A+j; tau[j]=1; }
    for(int i=0;i<nprimes;i++){
      uint64_t p=primes[i];
      uint64_t start=(A+p-1)/p*p;
      for(uint64_t x=start;x<A+B;x+=p){
        uint64_t j=x-A; int e=0;
        // x divisible by p; rem[j] still divisible by p (distinct primes removed)
        uint64_t v=rem[j]; while(v%p==0){ v/=p; e++; } rem[j]=v;
        tau[j]*=(e+1);
      }
    }
    // advance walkers while smallest head in [A,A+B)
    while(nw>1){
      int mi=0; for(int i=1;i<nw;i++) if(heads[i]<heads[mi]) mi=i;
      uint64_t h=heads[mi];
      if(h>=A+B) break;
      if(h<A){ fprintf(stderr,"head below block\n"); return 1; }
      uint64_t j=h-A;
      uint64_t r=rem[j]; uint32_t t=tau[j];
      t*=classify_rem(r);
      uint64_t nh=h+t; steps++;
      int merged=-1;
      for(int i=0;i<nw;i++) if(i!=mi && heads[i]==nh) merged=i;
      if(merged>=0){
        merge_vals[nmerges++]=nh;
        // remove mi
        heads[mi]=heads[nw-1]; nw--;
        printf("MERGE value=%llu steps=%llu walkers=%d\n",
          (unsigned long long)nh,(unsigned long long)steps,nw); fflush(stdout);
      }else{
        heads[mi]=nh;
      }
    }
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+(t1.tv_nsec-t0.tv_nsec)/1e9;
    uint64_t mn=heads[0],mx=heads[0];
    for(int i=0;i<nw;i++){ if(heads[i]<mn)mn=heads[i]; if(heads[i]>mx)mx=heads[i]; }
    printf("BLOCK A=%llu height=%llu steps=%llu walkers=%d min=%llu max=%llu elapsed=%.1f\n",
      (unsigned long long)A,(unsigned long long)(A+B-N),(unsigned long long)steps,nw,
      (unsigned long long)mn,(unsigned long long)mx,el);
    fflush(stdout);
    if(ckpt){
      char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ckpt);
      FILE*f=fopen(tmp,"w");
      fprintf(f,"N %llu\nnext_block %llu\nsteps %llu\nwalkers %d\n",
        (unsigned long long)N,(unsigned long long)(A+B),(unsigned long long)steps,nw);
      for(int i=0;i<nw;i++) fprintf(f,"head %llu\n",(unsigned long long)heads[i]);
      for(int i=0;i<nmerges;i++) fprintf(f,"merge %llu\n",(unsigned long long)merge_vals[i]);
      fclose(f); rename(tmp,ckpt);
    }
    if(nw==1){
      printf("MERGED steps=%llu final_merge=%llu height=%llu\n",
        (unsigned long long)steps,(unsigned long long)merge_vals[nmerges-1],
        (unsigned long long)(merge_vals[nmerges-1]-N));
      return 0;
    }
    block_start=A+B;
  }
  printf("NOT_MERGED_WITHIN_CAP steps=%llu walkers=%d\n",(unsigned long long)steps,nw);
  for(int i=0;i<nw;i++) printf("HEAD %llu\n",(unsigned long long)heads[i]);
  return 3;
}
