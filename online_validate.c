/* ============================================================================
 * ONLINE-PHASE VALIDATION
 *
 * build : gcc -O3 -march=native -fopenmp online_validate_ext.c -o online_validate_ext -lm
 * usage : ./online_validate_ext [n=4] [nruns=100] [seed=1]        (n in {2,4,8})
 ============================================================================*/
 
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

#define p      65537u            /* field size  (p = 2^16 + 1)                      */
#define d      3                 /* number of rounds (toy value, as in the paper)   */
#define NPAR   10                /* matrix digits per round                         */ 
#define MAXN2  16                /* maximum matrix dimension 2n                      */ 

typedef uint32_t u32; typedef uint64_t u64; typedef uint8_t u8;

static const int RAD[NPAR] = {3, 3, 5, 5, 3, 3, 14, 14, 3, 3};

static inline u32 addp(u32 a, u32 b) { u32 s = a + b; return s >= p ? s - p : s; }

static inline u32 subp(u32 a, u32 b) { return a >= b ? a - b : a + p - b; }

static inline u32 mulp(u32 a, u32 b) { return (u32)((u64)a * b % p); }

static u32 powp(u32 a, u32 e) { u32 r = 1; while (e) { if (e & 1) r = mulp(r, a); a = mulp(a, a); e >>= 1; } return r; }

static inline u32 invp(u32 a) { return powp(a, p - 2); }

static u64 sm64(u64 *s) { u64 z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }

/* SHAKE256 of the 5-byte nonce */
static const u64 RC[24] = {
    0x0000000000000001ULL,0x0000000000008082ULL,0x800000000000808AULL,0x8000000080008000ULL,0x000000000000808BULL,0x0000000080000001ULL,
    0x8000000080008081ULL,0x8000000000008009ULL,0x000000000000008AULL,0x0000000000000088ULL,0x0000000080008009ULL,0x000000008000000AULL,
    0x000000008000808BULL,0x800000000000008BULL,0x8000000000008089ULL,0x8000000000008003ULL,0x8000000000008002ULL,0x8000000000000080ULL,
    0x000000000000800AULL,0x800000008000000AULL,0x8000000080008081ULL,0x8000000000008080ULL,0x0000000080000001ULL,0x8000000080008008ULL};

static const int ROT[24] = {1,3,6,10,15,21,28,36,45,55,2,14,27,41,56,8,25,43,62,18,39,61,20,44};

static const int PIL[24] = {10,7,11,17,18,3,5,16,8,21,24,4,15,23,19,13,12,2,20,14,22,9,6,1};

static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }

static void keccakf(u64 s[25]) {
    for (int round = 0; round < 24; round++) { u64 bc[5], t;
        for (int i = 0; i < 5; i++) bc[i] = s[i]^s[i+5]^s[i+10]^s[i+15]^s[i+20];
        for (int i = 0; i < 5; i++) { t = bc[(i+4)%5]^rotl(bc[(i+1)%5],1); for (int j=0;j<25;j+=5) s[j+i]^=t; }
        t = s[1]; for (int i = 0; i < 24; i++) { int j = PIL[i]; u64 tmp = s[j]; s[j] = rotl(t, ROT[i]); t = tmp; }
        for (int j = 0; j < 25; j += 5) { for (int i=0;i<5;i++) bc[i]=s[j+i]; for (int i=0;i<5;i++) s[j+i]^=(~bc[(i+1)%5])&bc[(i+2)%5]; }
        s[0] ^= RC[round]; }
}

static void shake_xof(u64 nonce, u8 *out, size_t len) {
    u64 s[25] = {0}; s[0] = (nonce & 0xFFFFFFFFFFULL) | (0x1FULL << 40); s[16] = 0x8000000000000000ULL; keccakf(s);
    for (size_t off = 0;;) { size_t take = len - off < 136 ? len - off : 136; memcpy(out + off, s, take); off += take; if (off >= len) break; keccakf(s); }
}

/* Round matrices M_r (2n x 2n) and constants b_r over F_p */
static int n_, N2_;
static void xpow_add(u32 *blk, int n, int m, u32 c) { for (int j=0;j<n;j++){ int t=j+m,w=t/n; u32 e=(w&1)?(p-c)%p:c; blk[(t%n)*n+j]=addp(blk[(t%n)*n+j],e);} }

static void ident_add(u32 *blk, int n, u32 c) { for (int i=0;i<n;i++) blk[i*n+i]=addp(blk[i*n+i],c); }

static void assemble(const u32 *Ca, const u32 *Cb, int n, u32 *F) { int N2=2*n;
    for (int t=0;t<n;t++) for (int j=0;j<n;j++){ F[t*N2+j]=Ca[t*n+j]; F[t*N2+n+j]=Cb[t*n+j]; F[(n+t)*N2+j]=Cb[t*n+j]; F[(n+t)*N2+n+j]=Ca[t*n+j]; } }

static void matmul(const u32 *A, const u32 *B, u32 *C, int N) { u32 T[MAXN2*MAXN2];
    for (int i=0;i<N;i++) for (int j=0;j<N;j++){u64 s=0;for(int k=0;k<N;k++)s+=(u64)A[i*N+k]*B[k*N+j]%p;T[i*N+j]=(u32)(s%p);} memcpy(C,T,4*N*N); }

static void P_theta(int a1, int a2, int n, u32 *F) { int a3=7+((2*a1+a2+1)%3); u32 Ca[MAXN2*MAXN2/4]={0},Cb[MAXN2*MAXN2/4]={0}; int ex[3]={a3,a2,a1};
    for (int i=0;i<3;i++){xpow_add(Ca,n,ex[i],1);xpow_add(Cb,n,ex[i],1);} ident_add(Ca,n,2); ident_add(Cb,n,1); assemble(Ca,Cb,n,F); }

static void R_rot(int m0, int m1, int n, u32 *F) { u32 Ca[MAXN2*MAXN2/4]={0},Cb[MAXN2*MAXN2/4]={0};
    xpow_add(Ca,n,m0,1); ident_add(Ca,n,1); xpow_add(Cb,n,m1,1); assemble(Ca,Cb,n,F); }

static void derive(u64 nonce, u32 M[][MAXN2*MAXN2], u32 b[][MAXN2]) {
    int n = n_, N2 = N2_; u8 buf[136 + (size_t)d*MAXN2*4]; shake_xof(nonce, buf, 136 + (size_t)d*N2*4);
    for (int r = 0; r < d; r++) {
        const u8 *q = buf + 2*NPAR*r; int dg[NPAR];
        for (int i=0;i<NPAR;i++) dg[i]=((u32)q[2*i]|((u32)q[2*i+1]<<8))%RAD[i];
        u32 F[MAXN2*MAXN2], Mr[MAXN2*MAXN2]; memset(Mr,0,sizeof(u32)*N2*N2); for(int i=0;i<N2;i++) Mr[i*N2+i]=1;
        P_theta(1+dg[0],4+dg[1],n,F); matmul(F,Mr,Mr,N2);  R_rot(5+dg[2],10+dg[3],n,F); matmul(F,Mr,Mr,N2);
        P_theta(1+dg[4],4+dg[5],n,F); matmul(F,Mr,Mr,N2);  R_rot(14+dg[6],28+dg[7],n,F); matmul(F,Mr,Mr,N2);
        P_theta(1+dg[8],4+dg[9],n,F); matmul(F,Mr,Mr,N2);
        memcpy(M[r], Mr, 4*N2*N2);
        for (int i=0;i<N2;i++){ const u8 *w = buf + 136 + ((size_t)r*N2+i)*4; b[r][i]=((u32)w[0]|((u32)w[1]<<8)|((u32)w[2]<<16)|((u32)w[3]<<24))%p; }
    }
}

/* dense polynomials in the 4n-4 unknowns, degree <= 2 */
static int NV, MAXDEG, NM, BASE; static u8 (*MV)[4]; static u8 *MD; static int32_t *LOOK;
static int mkey(const u8 *v, int k) { int key=0,m=1; for(int t=0;t<k;t++){key+=(v[t]+1)*m;m*=BASE;} return key; }

static void enum_rec(int k, int pos, int minv, u8 *seq, int *cnt) {
    if (pos==k){ memcpy(MV[*cnt],seq,k); MD[*cnt]=k; LOOK[mkey(seq,k)]=*cnt; (*cnt)++; return; }
    for (int v=minv; v<NV; v++){ seq[pos]=v; enum_rec(k,pos+1,v,seq,cnt); } }

static void mono_build(int nv, int maxdeg) {
    NV=nv; MAXDEG=maxdeg; BASE=nv+1; double c=1; for(int i=1;i<=maxdeg;i++)c=c*(nv+i)/i; NM=(int)(c+0.5);
    MV=calloc(NM,4); MD=calloc(NM,1); size_t ls=1; for(int i=0;i<maxdeg;i++)ls*=BASE;
    LOOK=malloc(ls*sizeof(int32_t)); for(size_t i=0;i<ls;i++)LOOK[i]=-1;
    int cnt=0; u8 seq[4]; for(int k=0;k<=maxdeg;k++)enum_rec(k,0,0,seq,&cnt); }

static inline int mono_mul(int a, int b) { int da=MD[a],db=MD[b]; if(da+db>MAXDEG)return -1; u8 out[4]; int i=0,j=0,k=0;
    while(i<da||j<db){ if(j>=db||(i<da&&MV[a][i]<=MV[b][j])) out[k++]=MV[a][i++]; else out[k++]=MV[b][j++]; } return LOOK[mkey(out,k)]; }

static void poly_square_add(const u32 *a, u64 *acc, int *nz) { int m=0; for(int i=0;i<NM;i++) if(a[i]) nz[m++]=i;
    for(int x=0;x<m;x++) for(int y=x;y<m;y++){ int mm=mono_mul(nz[x],nz[y]); if(mm<0){fprintf(stderr,"degree overflow\n");exit(1);}
        u64 cf=(u64)a[nz[x]]*a[nz[y]]%p; if(x!=y)cf=cf*2%p; acc[mm]+=cf; } }

static void poly_affine(u32 **in, const u32 *M, const u32 *b, u32 **out, int rows, u64 *acc) {
    for(int i=0;i<rows;i++){ memset(acc,0,sizeof(u64)*NM);
        for(int j=0;j<N2_;j++){ u32 m=M[i*N2_+j]; if(!m)continue; const u32*a=in[j]; for(int t=0;t<NM;t++) if(a[t]) acc[t]+=(u64)m*a[t]; }
        acc[0]+=b[i]; for(int t=0;t<NM;t++) out[i][t]=(u32)(acc[t]%p); } }

static void poly_sbox_f(u32 **st, u32 **tmp, u64 *acc, int *nz) { int n=n_;
    for(int rr=0;rr<2;rr++){ memcpy(tmp[rr*n],st[rr*n],4*NM);
        for(int l=1;l<n;l++){ for(int t=0;t<NM;t++) acc[t]=st[rr*n+l][t]; poly_square_add(st[rr*n+l-1],acc,nz); for(int t=0;t<NM;t++) tmp[rr*n+l][t]=(u32)(acc[t]%p); } }
    for(int i=0;i<N2_;i++) memcpy(st[i],tmp[i],4*NM); }

/* rank of an N x N matrix over F_p */
static int rank_mod_p(u32 *W, int N) { int rank = 0;
    for (int col = 0; col < N && rank < N; col++) {
        int piv=-1; for (int r=rank;r<N;r++) if (W[(size_t)r*N+col]){piv=r;break;} if (piv<0) continue;
        if (piv!=rank) for (int k=col;k<N;k++){ u32 t=W[(size_t)rank*N+k]; W[(size_t)rank*N+k]=W[(size_t)piv*N+k]; W[(size_t)piv*N+k]=t; }
        u32 iv = invp(W[(size_t)rank*N+col]);
        for (int r=rank+1;r<N;r++){ u32 f=W[(size_t)r*N+col]; if(!f) continue;
            for (int k=col;k<N;k++) W[(size_t)r*N+k]=subp(W[(size_t)r*N+k], mulp(f, mulp(W[(size_t)rank*N+k], iv))); }
        rank++; }
    return rank;
}

int main(int argc, char **argv) {
    int n     = argc > 1 ? atoi(argv[1]) : 4;
    int nruns = argc > 2 ? atoi(argv[2]) : 100;
    u64 seed  = argc > 3 ? strtoull(argv[3], NULL, 10) : 1;
    if (n != 2 && n != 4 && n != 8) { fprintf(stderr, "n must be 2, 4 or 8\n"); return 1; }
    n_ = n; N2_ = 2 * n;

    mono_build(4 * n - 4, 2);                 /* 4n-4 unknowns (u,e), degree 2^{d-2} = 2 */
    int N = NM - 1;                           /* N_M^Ext = C(4n-2, 2) - 1 */

    printf("=== Iasta online-phase validation ===\n");
    printf("n = %d, d = %d, unknowns 4n-4 = %d, degree 2\n", n, d, 4*n-4);
    printf("N_M^Ext = C(4n-2,2) - 1 = %d   (claim: W is full rank = N_M^Ext)\n\n", N);

    double t0 = omp_get_wtime();
    int full = 0, minrank = N;
    #pragma omp parallel reduction(+:full) reduction(min:minrank)
    {
        u32 *W = malloc((size_t)N * N * 4);
        u32 **X = malloc(N2_*sizeof(u32*)), **Y = malloc(N2_*sizeof(u32*)), **T = malloc(N2_*sizeof(u32*));
        for (int i=0;i<N2_;i++){ X[i]=malloc(4*NM); Y[i]=malloc(4*NM); T[i]=malloc(4*NM); }
        u64 *acc = malloc(8*NM); int *nz = malloc(4*NM);
        u32 (*M)[MAXN2*MAXN2] = malloc(sizeof(u32)*d*MAXN2*MAXN2); u32 (*b)[MAXN2] = malloc(sizeof(u32)*d*MAXN2);
        #pragma omp for schedule(dynamic)
        for (int run = 0; run < nruns; run++) {
            u64 st = seed + 0x9E3779B97F4A7C15ULL * (u64)(run + 1);
            u64 base = sm64(&st) % ((1ULL << 40) - (u64)N);
            for (int e = 0; e < N; e++) {
                derive(base + e, M, b);
                for (int i=0;i<N2_;i++) memset(X[i], 0, 4*NM);
                for (int rr = 0; rr < 2; rr++) {                       /* state after A_0 and S_f, affine in (u,e) */
                    int bv = rr * (2*n - 2); const u32 *b0 = &b[0][rr*n];
                    X[rr*n][1 + bv] = 1; X[rr*n][0] = b0[0];           /* v_{rr,0} = u_{rr,0} + b_{0,rr,0} */
                    for (int l = 1; l < n; l++) { u32 *y = X[rr*n + l];
                        y[1 + bv + (n-1) + (l-1)] = 1;                 /* + e_{rr,l} */
                        y[1 + bv + (l-1)] = mulp(2, b0[l-1]);          /* + 2 b_{0,rr,l-1} u_{rr,l-1} */
                        y[0] = addp(b0[l], mulp(b0[l-1], b0[l-1])); }  /* + b_{0,rr,l} + b_{0,rr,l-1}^2 */
                }
                u32 **cur = X, **oth = Y;
                for (int i = 1; i < d; i++) {                          /* first S-box already peeled: start at round 1 */
                    if (i == d - 1) { poly_affine(cur, M[i], b[i], oth, 1, acc); break; }
                    poly_affine(cur, M[i], b[i], oth, N2_, acc); { u32 **s = cur; cur = oth; oth = s; }
                    poly_sbox_f(cur, T, acc, nz);
                }
                const u32 *w = oth[0];
                for (int t = 1; t < NM; t++) W[(size_t)e*N + (t-1)] = w[t];
            }
            int rk = rank_mod_p(W, N);
            if (rk == N) full++;
            if (rk < minrank) minrank = rk;
        }
        for (int i=0;i<N2_;i++){ free(X[i]); free(Y[i]); free(T[i]); }
        free(X); free(Y); free(T); free(acc); free(nz); free(M); free(b); free(W);
    }

    printf("rank = N_M^Ext (=%d) in %d / %d runs   (min rank observed %d)   [%.1f s, %d threads]\n",
           N, full, nruns, minrank, omp_get_wtime() - t0, omp_get_max_threads());
    return 0;
}
