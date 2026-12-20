// Erdős #389 minimal-k search by incremental prime valuations.
// R_k = prod_{i=0}^{k-1}(n+k+i) / prod_{i=0}^{k-1}(n+i),  D_p(k)=v_p(R_k).
// R_{k+1}/R_k = (n+2k)(n+2k+1)/(n+k)^2, so D updates by factoring three
// integers per step. D_p is kept for p <= n+Kmax (larger p never divide a
// denominator in range, so D_p>=0 there). Integers are factored in blocks
// by a segmented sieve. Optional certificate: uint32 witness prime w_k with
// D_{w_k}(k) < 0 for every k < k_min (binary little-endian).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static int8_t *D; static int want_cert=0; static int D2val=0; static uint32_t Dlim;
static long negcount = 0;
static uint32_t *stack; static size_t stack_sz=0, stack_cap=0;
static void push_witness(uint32_t p){
    if(stack_sz==stack_cap){ stack_cap = stack_cap? stack_cap*2 : 1024;
        stack = realloc(stack, stack_cap*sizeof(uint32_t));
        if(!stack){perror("realloc"); exit(1);} }
    stack[stack_sz++]=p;
}
static inline void apply_delta(uint32_t p, int delta){
    if(p>Dlim) return;
    if(p==2){ int old=D2val; int nw=old+delta; D2val=nw;
        if(old>=0 && nw<0){ negcount++; if(want_cert) push_witness(p); }
        else if(old<0 && nw>=0){ negcount--; } return; }
    int old = D[p>>1]; int nw = old + delta;
    if(nw>120 || nw<-120){ fprintf(stderr,"D overflow p=%u\n",p); exit(1); }
    D[p>>1]=(int8_t)nw;
    if(old>=0 && nw<0){ negcount++; if(want_cert) push_witness(p); }
    else if(old<0 && nw>=0){ negcount--; }
}
typedef struct { uint32_t p[9]; uint8_t e[9]; uint8_t cnt; uint8_t pad[6]; } Fac;
static inline void apply_fac(const Fac *f, int coeff){
    for(int i=0;i<f->cnt;i++) apply_delta(f->p[i], coeff*(int)f->e[i]);
}
// segmented factorisation of [L,R) into fac[0..R-L)
static void segment_factor(uint32_t L, uint32_t R, Fac *fac, uint32_t *rem,
                           const uint32_t *primes, int npr){
    uint32_t len = R-L;
    memset(fac,0,(size_t)len*sizeof(Fac));
    for(uint32_t i=0;i<len;i++) rem[i]=L+i;
    for(int i=0;i<npr;i++){ uint32_t p=primes[i];
        if((uint64_t)p*p>=R && p>=L) break;
        uint64_t s = ((L + p - 1)/p)*(uint64_t)p;
        for(uint64_t m=s;m<R;m+=p){ uint32_t idx=(uint32_t)(m-L);
            // p | m and p not yet divided out, so p | rem[idx]
            int e=0; while(rem[idx]%p==0){ rem[idx]/=p; e++; }
            Fac *f=&fac[idx]; f->p[f->cnt]=p; f->e[f->cnt]=(uint8_t)e; f->cnt++;
        }
    }
    for(uint32_t i=0;i<len;i++) if(rem[i]>1){
        Fac *f=&fac[i]; f->p[f->cnt]=rem[i]; f->e[f->cnt]=1; f->cnt++;
    }
}
int main(int argc, char**argv){
    if(argc<3){ fprintf(stderr,"usage: %s n Kmax [certfile]\n",argv[0]); return 2; }
    long n = atol(argv[1]); long Kmax = atol(argv[2]);
    FILE *cert = NULL;
    if(argc>3){ want_cert=1; cert=fopen(argv[3],"wb"); if(!cert){perror("cert"); return 1;} }
    uint32_t Nmax = (uint32_t)(n + 2*Kmax + 2);
    uint32_t LIM = (uint32_t)sqrt((double)Nmax)+1;
    char *iscomp = calloc(LIM+1,1);
    uint32_t *primes = malloc((LIM+1)*sizeof(uint32_t)); int npr=0;
    for(uint32_t i=2;i<=LIM;i++) if(!iscomp[i]){ primes[npr++]=i;
        if((uint64_t)i*i<=LIM) for(uint32_t j=i*i;j<=LIM;j+=i) iscomp[j]=1; }
    Dlim = (uint32_t)(n + Kmax);
    // |D_p| <= a + log2(2x) (see THEORY.md); require < 120 for int8 storage
    if((n-1) + 64 - __builtin_clzll(2*(unsigned long long)(n+Kmax)) >= 120){
        fprintf(stderr,"range too large for int8 D\n"); return 2; }
    D = calloc((size_t)Dlim/2 + 2, sizeof(int8_t));
    if(!D){perror("calloc D"); return 1;}
    const long B = 1<<21;
    Fac *f1 = malloc((B+2)*sizeof(Fac));
    Fac *f2 = malloc((2*B+4)*sizeof(Fac));
    uint32_t *rem1 = malloc((B+2)*sizeof(uint32_t));
    uint32_t *rem2 = malloc((2*B+4)*sizeof(uint32_t));
    if(!f1||!f2||!rem1||!rem2){perror("malloc"); return 1;}
    long found = -1;
    for(long K0=1; K0<=Kmax && found<0; K0+=B){
        long K1 = K0+B; if(K1>Kmax+1) K1=Kmax+1;
        uint32_t L1=(uint32_t)(n+K0), R1=(uint32_t)(n+K1);
        uint32_t L2=(uint32_t)(n+2*K0), R2=(uint32_t)(n+2*K1);
        segment_factor(L1,R1,f1,rem1,primes,npr);
        segment_factor(L2,R2,f2,rem2,primes,npr);
        for(long k=K0;k<K1;k++){
            if(k==1){
                uint32_t x=(uint32_t)n;
                for(int i=0;i<npr && (uint64_t)primes[i]*primes[i]<=x;i++){
                    uint32_t p=primes[i]; int e=0;
                    while(x%p==0){x/=p;e++;}
                    if(e) apply_delta(p,-e);
                }
                if(x>1) apply_delta(x,-1);
                apply_fac(&f1[(n+1)-L1], +1); // n+1 = n+k
            }
            if(negcount==0){ found=k; break; }
            if(cert){
                uint32_t w=0;
                while(stack_sz>0){ uint32_t cand=stack[--stack_sz];
                    if(cand==2 ? D2val<0 : D[cand>>1]<0){ w=cand; stack[stack_sz++]=cand; break; } }
                if(!w){ fprintf(stderr,"no witness at k=%ld\n",k); return 1; }
                fwrite(&w, sizeof(uint32_t), 1, cert);
            }
            if(k==Kmax) break;
            apply_fac(&f2[(n+2*k)-L2],   +1);
            apply_fac(&f2[(n+2*k+1)-L2], +1);
            apply_fac(&f1[(n+k)-L1],     -2);
        }
        fprintf(stderr,"n=%ld k<=%ld neg=%ld\n", n, K1-1, negcount);
    }
    if(cert) fclose(cert);
    if(found>0) printf("n=%ld k_min=%ld\n", n, found);
    else printf("n=%ld no witness k<=%ld\n", n, Kmax);
    return 0;
}
