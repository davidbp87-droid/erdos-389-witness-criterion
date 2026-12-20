// Independent verifier for Erdős #389 certificates (shares no code with search.c).
// D_p(k) via Legendre: sum_e floor((2x-a)/p^e)+floor(a/p^e)-2floor(x/p^e),
// a=n-1, x=n+k-1. Usage:
//   verify N KMIN CERTFILE     minimality cert (uint32 w_k, D_{w_k}(k)<0, k<KMIN)
//                              plus D_p(KMIN)>=0 for all primes p<=n+KMIN-1
//   verify --lower N KMAX CERT no witness k<=KMAX
//   verify --check N K         single pair
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static long Dval(long n, long k, long p){
    long a=n-1, x=n+k-1, N=2*x-a, tot=0;
    for(long q=p; q<=N; ){
        tot += N/q + a/q - 2*(x/q);
        if(q > N/p) break;
        q *= p;
    }
    return tot;
}
static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){ return (__uint128_t)a*b%m; }
static uint64_t powmod(uint64_t a,uint64_t d,uint64_t m){
    uint64_t r=1; while(d){ if(d&1) r=mulmod(r,a,m); a=mulmod(a,a,m); d>>=1; } return r;
}
static int is_prime(uint32_t m){
    if(m<2) return 0;
    static const uint32_t small[]={2,3,5,7,11,13,17,19,23,29,31,37};
    for(int i=0;i<12;i++){ if(m%small[i]==0) return m==small[i]; }
    uint32_t d=m-1; int r=0; while(!(d&1)){d>>=1;r++;}
    static const uint32_t bases[]={2,7,61}; // deterministic for m<2^32
    for(int i=0;i<3;i++){ uint32_t a=bases[i]; if(a>=m) continue;
        uint64_t x=powmod(a,d,m);
        if(x==1||x==m-1) continue;
        int ok=0; for(int j=0;j<r-1;j++){ x=mulmod(x,x,m); if(x==m-1){ok=1;break;} }
        if(!ok) return 0;
    }
    return 1;
}
static uint8_t *prime_bits=NULL; // odd-only sieve up to n+kmax
static int is_prime_fast(uint32_t m){
    if(m<2) return 0; if(m==2) return 1; if(!(m&1)) return 0;
    return !(prime_bits[(m>>1)>>3] >> ((m>>1)&7) & 1);
}
static int check_cert(long n, long kmax, const char*path){
    long LIM=n+kmax+2;
    prime_bits=calloc((LIM/2+8)/8,1);
    for(long p=3;p*p<=LIM;p+=2) if(is_prime_fast(p))
        for(long j=p*p;j<=LIM;j+=2*p) prime_bits[(j>>1)>>3] |= 1<<((j>>1)&7);
    FILE*f=fopen(path,"rb"); if(!f){perror("cert"); return 0;}
    const long CH=1<<20; uint32_t *buf=malloc(CH*sizeof(uint32_t));
    long k=1;
    while(k<=kmax){
        long want = kmax-k+1; if(want>CH) want=CH;
        if(fread(buf,sizeof(uint32_t),want,f)!=(size_t)want){
            fprintf(stderr,"cert too short at k=%ld\n",k); fclose(f); return 0; }
        for(long i=0;i<want;i++,k++){
            uint32_t w=buf[i];
            int wprime = ((long)w<=LIM) ? is_prime_fast(w) : is_prime(w);
            if(!wprime){ fprintf(stderr,"k=%ld witness %u not prime\n",k,w); fclose(f); return 0; }
            if(Dval(n,k,w)>=0){ fprintf(stderr,"k=%ld D_%u>=0\n",k,w); fclose(f); return 0; }
        }
    }
    fclose(f);
    printf("cert OK: %ld failure witnesses valid (n=%ld)\n",kmax,n);
    return 1;
}
static int check_pair(long n, long k){
    // Lemma (THEORY.md): if D_p(k)<0 then p divides x-r for some integer
    // r with 0<=r<a/2, where a=n-1, x=n+k-1. So it suffices to factor the
    // numbers x-r (r<a/2) and evaluate D_p at their prime divisors.
    long a=n-1, x=n+k-1;
    long rmax = (a-1)/2; if(a==1) rmax=0;
    // primes up to sqrt(x) for trial division
    long LIM=1; while(LIM*LIM<=x) LIM++;
    uint8_t *comp=calloc(LIM+1,1);
    long *primes=malloc((LIM+1)*sizeof(long)); long npr=0;
    for(long p=2;p<=LIM;p++) if(!comp[p]){ primes[npr++]=p;
        if(p*p<=LIM) for(long j=p*p;j<=LIM;j+=p) comp[j]=1; }
    long worst=1000000, argmin=-1;
    // collect candidate primes (with duplicates removed by small linear scan)
    long cand[4096]; int ncand=0;
    for(long r=0;r<=rmax;r++){
        long m=x-r;
        for(long i=0;i<npr && primes[i]*primes[i]<=m;i++){
            long p=primes[i];
            if(m%p==0){ while(m%p==0) m/=p;
                int seen=0; for(int j=0;j<ncand;j++) if(cand[j]==p) seen=1;
                if(!seen){ if(ncand>=4096){fprintf(stderr,"too many candidate primes\n"); exit(2);} cand[ncand++]=p; }
            }
        }
        if(m>1){ int seen=0; for(int j=0;j<ncand;j++) if(cand[j]==m) seen=1;
            if(!seen){ if(ncand>=4096){fprintf(stderr,"too many candidate primes\n"); exit(2);} cand[ncand++]=m; } }
    }
    for(int i=0;i<ncand;i++){
        long d=Dval(n,k,cand[i]);
        if(d<worst){worst=d;argmin=cand[i];}
        if(d<0){ printf("n=%ld k=%ld NOT witness: D_%ld=%ld\n",n,k,cand[i],d);
                 free(comp); free(primes); return 0; }
    }
    printf("n=%ld k=%ld witness OK (checked %d candidate primes, min D_p=%ld at p=%ld; all other p have D_p>=0 by lemma)\n",
           n,k,ncand,worst,argmin);
    free(comp); free(primes); return 1;
}
int main(int argc,char**argv){
    if(argc>=2 && !strcmp(argv[1],"--check")) return check_pair(atol(argv[2]),atol(argv[3]))?0:1;
    if(argc>=2 && !strcmp(argv[1],"--lower")) return check_cert(atol(argv[2]),atol(argv[3]),argv[4])?0:1;
    long n=atol(argv[1]), kmin=atol(argv[2]);
    if(!check_cert(n,kmin-1,argv[3])) return 1;
    return check_pair(n,kmin)?0:1;
}
