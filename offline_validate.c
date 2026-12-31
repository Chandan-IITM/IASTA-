/* ============================================================================
 *  OFFLINE-PHASE VALIDATION 
 *
 *  build :  gcc -O3 -march=native -fopenmp offline_validate.c -o offline_validate -lm
 *  usage :  ./offline_validate [n=8] [nruns=100] [seed=1]
 * ============================================================================ */
 
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define p      65537u          /* field size  (p = 2^16 + 1)                      */
#define r      3               /* number of Theta-transformations (Iasta-4/5)     */
#define d      3               /* number of rounds (toy value, as in the paper)   */
#define NPAR   10              /* matrix digits per round                         */
#define NMAX   64              /* max ring dimension n                            */

typedef uint32_t u32; typedef uint64_t u64; typedef uint8_t u8;

/* digit radii for one round: (a1,a2) of theta1 | rot1 | (a1,a2) theta2 | rot2 | theta3 */
static const int RAD[NPAR] = {3, 3, 5, 5, 3, 3, 14, 14, 3, 3};

/* ----------------------------------- F_p ----------------------------------- */
static inline u32 addp(u32 a, u32 b) { u32 s = a + b; return s >= p ? s - p : s; }
static inline u32 mulp(u32 a, u32 b) { return (u32)((u64)a * b % p); }

/* splitmix64 : only used to pick an independent random start for each trial */
static u64 sm64(u64 *s) { u64 z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }

/* --------------------- SHAKE256 of the 5-byte nonce (one block) --------------------- */
static const u64 RC[24] = {
    0x0000000000000001ULL,0x0000000000008082ULL,0x800000000000808AULL,0x8000000080008000ULL,0x000000000000808BULL,0x0000000080000001ULL,
    0x8000000080008081ULL,0x8000000000008009ULL,0x000000000000008AULL,0x0000000000000088ULL,0x0000000080008009ULL,0x000000008000000AULL,
    0x000000008000808BULL,0x800000000000008BULL,0x8000000000008089ULL,0x8000000000008003ULL,0x8000000000008002ULL,0x8000000000000080ULL,
    0x000000000000800AULL,0x800000008000000AULL,0x8000000080008081ULL,0x8000000000008080ULL,0x0000000080000001ULL,0x8000000080008008ULL};

static const int ROT[24] = {1,3,6,10,15,21,28,36,45,55,2,14,27,41,56,8,25,43,62,18,39,61,20,44};
static const int PIL[24] = {10,7,11,17,18,3,5,16,8,21,24,4,15,23,19,13,12,2,20,14,22,9,6,1};

static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }

static void keccakf(u64 s[25]) {
    for (int round = 0; round < 24; round++) {
        u64 bc[5], t;
        for (int i = 0; i < 5; i++) bc[i] = s[i] ^ s[i+5] ^ s[i+10] ^ s[i+15] ^ s[i+20];
        for (int i = 0; i < 5; i++) { t = bc[(i+4)%5] ^ rotl(bc[(i+1)%5], 1); for (int j = 0; j < 25; j += 5) s[j+i] ^= t; }
        t = s[1];
        for (int i = 0; i < 24; i++) { int j = PIL[i]; u64 tmp = s[j]; s[j] = rotl(t, ROT[i]); t = tmp; }
        for (int j = 0; j < 25; j += 5) { for (int i = 0; i < 5; i++) bc[i] = s[j+i]; for (int i = 0; i < 5; i++) s[j+i] ^= (~bc[(i+1)%5]) & bc[(i+2)%5]; }
        s[0] ^= RC[round];
    }
}

/* first 136 bytes of SHAKE256(5-byte little-endian nonce): enough for the round-d digits */
static void shake_block(u64 nonce, u8 out[136]) {
    u64 s[25] = {0};
    s[0]  = (nonce & 0xFFFFFFFFFFULL) | (0x1FULL << 40);   /* 5 nonce bytes + SHAKE domain byte */
    s[16] = 0x8000000000000000ULL;                          /* padding bit at end of the rate   */
    keccakf(s);
    memcpy(out, s, 136);
}

/* ------------------------- ring R_p = F_p[X]/(X^n + 1) ------------------------- */
/* a ring element is a length-n coefficient vector; add coef*X^exp with X^n = -1  */
static inline void add_xpow(u32 *e, int exp, u32 coef, int n) {
    int wraps = exp / n, pos = exp % n;
    e[pos] = addp(e[pos], (wraps & 1) ? (p - coef) % p : coef);      /* odd #wraps flips the sign */
}

/* negacyclic product  out = f * g  mod (X^n + 1) */
static void ring_mul(const u32 *f, const u32 *g, u32 *out, int n) {
    u64 acc[2 * NMAX]; for (int k = 0; k < 2 * n; k++) acc[k] = 0;
    for (int i = 0; i < n; i++) if (f[i]) for (int j = 0; j < n; j++) acc[i + j] += (u64)f[i] * g[j];
    for (int k = 0; k < n; k++) out[k] = addp((u32)(acc[k] % p), p - (u32)(acc[k + n] % p));  /* X^{k+n} = -X^k */
}

/* ------- 2x2 matrix over R_p of the form [[a, b], [b, a]], stored as (a, b) ------- */
typedef struct { u32 a[NMAX], b[NMAX]; } mat_t;

/* Theta-transformation matrix  P_Theta = [[p_theta + 1, p_theta], [p_theta, p_theta + 1]]
 * with  p_theta(X) = X^alpha3 + X^alpha2 + X^alpha1 + 1,  alpha3 = 7 + (2a1 + a2 + 1 mod 3). */
static mat_t P_theta(int alpha1, int alpha2, int n) {
    int alpha3 = 7 + ((2 * alpha1 + alpha2 + 1) % 3);
    u32 ptheta[NMAX]; for (int i = 0; i < n; i++) ptheta[i] = 0;
    add_xpow(ptheta, alpha1, 1, n); add_xpow(ptheta, alpha2, 1, n); add_xpow(ptheta, alpha3, 1, n); add_xpow(ptheta, 0, 1, n);
    mat_t M; for (int i = 0; i < n; i++) { M.a[i] = ptheta[i]; M.b[i] = ptheta[i]; }
    M.a[0] = addp(M.a[0], 1);                                        /* a = p_theta + 1, b = p_theta */
    return M;
}

/* word-rotation matrix  R = [[X^mu0 + 1, X^mu1], [X^mu1, X^mu0 + 1]] */
static mat_t R_rot(int mu0, int mu1, int n) {
    mat_t M; for (int i = 0; i < n; i++) { M.a[i] = 0; M.b[i] = 0; }
    add_xpow(M.a, mu0, 1, n); M.a[0] = addp(M.a[0], 1);              /* a = X^mu0 + 1 */
    add_xpow(M.b, mu1, 1, n);                                        /* b = X^mu1     */
    return M;
}

/* product of two [[a,b],[b,a]] matrices : A = Xa Ya + Xb Yb,  B = Xa Yb + Xb Ya */
static mat_t mat_mul(const mat_t *X, const mat_t *Y, int n) {
    mat_t M; u32 t1[NMAX], t2[NMAX];
    ring_mul(X->a, Y->a, t1, n); ring_mul(X->b, Y->b, t2, n); for (int k = 0; k < n; k++) M.a[k] = addp(t1[k], t2[k]);
    ring_mul(X->a, Y->b, t1, n); ring_mul(X->b, Y->a, t2, n); for (int k = 0; k < n; k++) M.b[k] = addp(t1[k], t2[k]);
    return M;
}

static int mat_eq(const mat_t *X, const mat_t *Y, int n) {
    for (int i = 0; i < n; i++) if (X->a[i] != Y->a[i] || X->b[i] != Y->b[i]) return 0;
    return 1;
}

/* M_{d,nc} = P_Theta3 R2 P_Theta2 R1 P_Theta1  from 10 digits (dg0..dg9) */
static mat_t M_from_digits(const int *dg, int n) {
    mat_t M, f; for (int i = 0; i < n; i++) { M.a[i] = (i == 0); M.b[i] = 0; }   /* identity: a = 1, b = 0 */
    f = P_theta(1 + dg[0], 4 + dg[1], n); M = mat_mul(&f, &M, n);
    f = R_rot  (5 + dg[2], 10 + dg[3], n); M = mat_mul(&f, &M, n);
    f = P_theta(1 + dg[4], 4 + dg[5], n); M = mat_mul(&f, &M, n);
    f = R_rot  (14 + dg[6], 28 + dg[7], n); M = mat_mul(&f, &M, n);
    f = P_theta(1 + dg[8], 4 + dg[9], n); M = mat_mul(&f, &M, n);
    return M;
}

/* round-d matrix digits of a nonce, read from the toy XOF */
static void digits_of_nonce(u64 nonce, int *dg) {
    u8 buf[136]; shake_block(nonce, buf);
    const u8 *q = buf + 2 * NPAR * d;
    for (int i = 0; i < NPAR; i++) dg[i] = ((u32)q[2 * i] | ((u32)q[2 * i + 1] << 8)) % RAD[i];
}

static double binom(int a, int b) { double v = 1; for (int i = 1; i <= b; i++) v = v * (a - b + i) / i; return v; }

int main(int argc, char **argv) {
    int n     = argc > 1 ? atoi(argv[1]) : 8;
    int nruns = argc > 2 ? atoi(argv[2]) : 100;
    u64 seed  = argc > 3 ? strtoull(argv[3], NULL, 10) : 1;
    if (n < 2 || n > NMAX || (n & (n - 1))) { fprintf(stderr, "n must be a power of two in [2,64]\n"); return 1; }
    int N2 = 2 * n;

    /* ---- the TARGET: a FAVOURABLE matrix M_d with r = 3 DISTINCT Theta-transforms ----
     * digits chosen so that theta1=(a1,a2)=(1,4), theta2=(2,5), theta3=(3,6) are distinct;
     * rotations at their smallest offsets.  (Any 3 distinct thetas give the same probability.) */
    int tgt[NPAR] = {0, 0,  0, 0,  1, 1,  0, 0,  2, 2};
    mat_t M_d = M_from_digits(tgt, n);

    /* ---- THEORETICAL PREDICTION (Subsec. 3.1) ---- */
    int rfact = 6;                                        /* r! for r = 3 */
    double P_parts = binom(r + 8, r);                     /* |P^(r)|   = C(r+8, r)  distinct Theta-parts */
    double R_parts = 25.0 * 196.0;                        /* |R^(r-1)| = |R_1|*|R_2| rotation parts      */
    double two_tau = (pow(9, r) / rfact) * R_parts;       /* 2^tau_eff = (9^r / r!) * |R^(r-1)|           */
    double tau_eff = log2(two_tau);
    double Pr_Md   = 1.0 / two_tau;                       /* Pr[M_d] = 2^-tau_eff */
    double N_M     = binom(N2 + (1 << (d - 1)), N2) - 1;  /* N_M = C(2n + 2^{d-1}, 2n) - 1 (basic attack) */

    printf("=== Iasta offline-phase validation  (family iasta4, r = %d) ===\n", r);
    printf("parameters : p = %u,  n = %d,  d = %d,  r = %d,  state dim 2n = %d\n", p, n, d, r, N2);
    printf("target M_d : FAVOURABLE (3 distinct Theta-transforms)\n");
    printf("             theta1 (a1,a2,a3) = (1,4,%d),  theta2 = (2,5,%d),  theta3 = (3,6,%d)\n",
           7 + ((2*1+4+1)%3), 7 + ((2*2+5+1)%3), 7 + ((2*3+6+1)%3));
    printf("             rotations (mu0,mu1) = (5,10) and (14,28)\n\n");

    printf("--- theoretical prediction ---\n");
    printf("|P^(r)|  distinct Theta-parts        : C(%d,%d) = %.0f\n", r + 8, r, P_parts);
    printf("|R^(r-1)| rotation parts             : 25 * 196 = %.0f\n", R_parts);
    printf("2^tau_eff = (9^r / r!) * |R^(r-1)|   : %.0f   ->  tau_eff = %.3f\n", two_tau, tau_eff);
    printf("Pr[M_d] = 2^-tau_eff                 : %.3e\n", Pr_Md);
    printf("E[XOF per weak nonce] = 2^tau_eff    : %.0f\n", two_tau);
    printf("N_M = C(2n+2^{d-1},2n)-1  (= N_E)    : %.0f  weak nonces for the online phase\n", N_M);
    printf("=> full offline cost N_E * 2^tau_eff : %.3e  (2^%.2f)\n\n", N_M * two_tau, log2(N_M * two_tau));

    /* ---- EXPERIMENT: nruns independent runs; each counts XOF evaluations to find one weak nonce ---- */
    double t0 = omp_get_wtime();
    long long cap = (long long)(100.0 * two_tau);         /* runaway guard; never reached in practice */
    long long *iters = malloc(sizeof(long long) * nruns);
    #pragma omp parallel for schedule(dynamic)
    for (int run = 0; run < nruns; run++) {
        u64 st = seed + 0x9E3779B97F4A7C15ULL * (u64)(run + 1);
        u64 start = sm64(&st) & ((1ULL << 40) - 1);       /* independent random 40-bit start */
        long long it = 0; int dg[NPAR];
        for (u64 nc = start; it < cap; nc++) {
            it++;
            digits_of_nonce(nc, dg);
            mat_t M = M_from_digits(dg, n);
            if (mat_eq(&M, &M_d, n)) break;               /* weak nonce found: M_{d,nc} == M_d */
        }
        iters[run] = it;
    }
    double secs = omp_get_wtime() - t0;

    double sum = 0; for (int i = 0; i < nruns; i++) sum += (double)iters[i];
    double avg = sum / nruns;                             /* average XOF evaluations over the nruns runs */

    printf("--- experiment : average over %d runs (XOF evaluations to find one weak nonce) ---\n", nruns);
    printf("theoretical prediction  2^tau_eff    : %.0f   (2^%.3f)\n", two_tau, tau_eff);
    printf("experimental average over %-4d runs   : %.0f   (2^%.3f)\n", nruns, avg, log2(avg));
    printf("ratio  experiment / theory           : %.4f        [%.1f s, %d threads]\n", avg / two_tau, secs, omp_get_max_threads());
    free(iters);
    return 0;
}
