/*
 * cc_gmp_v40.c - Cunningham chain search engine, generation 40 (CPU).
 *
 * Finds Cunningham chains of the first kind (p, 2p+1, 4p+3, ...) or of the
 * second kind (p, 2p-1, 4p-3, ...) whose start p lies in a given range.
 *
 *   Build:  gcc -O3 -march=native -Wall -Wextra -o cc_gmp_v40 cc_gmp_v40.c -lgmp -lpthread -lm
 *   Test:   ./cc_gmp_v40 --test
 *   Sweep:  ./cc_gmp_v40 --kind 1 --bits 89 --prefix 0b1011 --target 18 --sequential -o found.txt
 *   Hunt:   ./cc_gmp_v40 --kind 2 --bits-min 70 --bits-max 72 --target 16 --time 3600 -o found.txt
 *
 * README_v40.md describes the design, the correctness argument, the tests
 * and the benchmark recipe. In short:
 *
 * Chains. Term i of a chain started at p is t_i = 2^i (p+1) - 1 (first kind)
 * or t_i = 2^i (p-1) + 1 (second kind). For a prime q > 2, q divides t_i
 * exactly when p = 2^-i - 1 (first kind) or p = 1 - 2^-i (second kind),
 * modulo q. The sieve "depth" D asks t_0 .. t_{D-1} to be free of every
 * prime factor q <= S (the sieve limit). Since every term is larger than S,
 * a chain of length >= D can never be removed by the sieve.
 *
 * Lattice. M = 2*3*5*...*P (P <= 97, chosen from the range size). The start
 * p is written p = P0 + a + Q*M with 0 <= a < M, where a has an allowed
 * residue modulo every lattice prime, P0 = floor(lo/M)*M, and Q >= 0 is the
 * position on the "line" a. The residues of a are mixed-radix digits, one
 * per lattice prime; one digit (the one with the most residues) is the
 * "inner" digit. A "group" is the set of lines that share all other digits.
 * A work unit is (group g, segment s): all lines of g, Q in segment s.
 * A sweep numbers groups in mixed radix; a hunt draws each digit at random,
 * so it needs no group numbers and accepts any number of groups.
 *
 * Sieve. For a sieve prime q (P < q <= S) and line a, p is divisible-bad
 * (q divides some t_i, i < D) exactly when (Qb + Q + a*M^-1) mod q falls in
 * a set G_q of at most D residues. Each line is sieved over a bit array of
 * Q positions: small primes are applied by stamping precomputed periodic
 * masks (vectorizable), then the remaining primes walk a list of non-zero
 * words and drop words that become zero.
 *
 * Survivors. Each surviving p gets a base-2 strong probable-prime test
 * (Montgomery arithmetic below 2^127, GMP above). If p passes, the chain is
 * followed forwards and backwards; chains of at least --log terms are
 * confirmed with mpz_probab_prime_p(n, 25) and written as
 * "CC<len><a|b> 0x<root in hex>", the format of the earlier engines.
 *
 * Modes. --sequential sweeps every unit of the range in order, with
 * checkpoints, and is complete: every chain of length >= max(log, depth)
 * whose root lies in the range is reported exactly once. Without
 * --sequential the engine hunts: it samples random units from one or more
 * bit bands until --time runs out or it is stopped.
 */

#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <gmp.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/random.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

typedef uint8_t u8;
typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

#define V40_NAME            "cc_gmp_v40"
#define V40_VERSION         "40.0"
#define CKPT_MAGIC          V40_NAME " checkpoint 3"   /* 3: check line, output hash */

#define MAX_CHAIN           64          /* longest chain the analysis follows  */
#define LATTICE_PRIME_CAP   97u         /* 97# < 2^121, 101# > 2^127           */
#define MAX_LAT             25          /* number of primes <= 97              */
#define SIEVE_LIMIT_MIN     128u
#define SIEVE_LIMIT_MAX     100000u
#define SIEVE_LIMIT_DEF     20000u
#define STAMP_LIMIT_DEF     300u
#define SEG_WORDS_DEF       2048u
#define SEG_WORDS_MAX       65536u
#define NQ_BITS_MAX         62          /* positions per line < 2^62           */
#define BITS_MIN            20
#define BITS_MAX            256

/* ======================================================================
 * Utilities
 * ====================================================================== */

__attribute__((noreturn, format(printf, 1, 2)))
static void die(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "error: ");
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
    exit(2);
}

static void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory (%zu bytes)", n);
    return p;
}

static void *xcalloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz ? sz : 1);
    if (!p) die("out of memory (%zu x %zu bytes)", n, sz);
    return p;
}

/* 64-byte aligned allocation (whole cache lines; friendly to wide vectors). */
static void *xmalloc64(size_t n)
{
    size_t rounded = (n + 63) & ~(size_t)63;
    void *p = aligned_alloc(64, rounded ? rounded : 64);
    if (!p) die("out of memory (%zu bytes)", n);
    return p;
}

/* printf into a new string. */
static char *xsprintf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    const int n = vsnprintf(NULL, 0, fmt, ap);
    va_end(ap);
    if (n < 0) die("bad format");
    char *b = xmalloc((size_t)n + 1);
    va_start(ap, fmt);
    vsnprintf(b, (size_t)n + 1, fmt, ap);
    va_end(ap);
    return b;
}

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void sleep_sec(double s)
{
    struct timespec ts;
    ts.tv_sec = (time_t)s;
    ts.tv_nsec = (long)((s - (double)ts.tv_sec) * 1e9);
    nanosleep(&ts, NULL);
}

/* --- mpz <-> unsigned __int128 (needs 64-bit limbs; checked in main) --- */

static u128 mpz_get_u128(const mpz_t z)
{
    size_t n = mpz_size(z);
    u128 lo = n > 0 ? (u128)mpz_getlimbn(z, 0) : 0;
    u128 hi = n > 1 ? (u128)mpz_getlimbn(z, 1) : 0;
    return lo | (hi << 64);
}

static void mpz_set_u128(mpz_t z, u128 v)
{
    mpz_set_ui(z, (unsigned long)(u64)(v >> 64));
    mpz_mul_2exp(z, z, 64);
    mpz_add_ui(z, z, (unsigned long)(u64)v);
}

static double mpz_log2(const mpz_t z)
{
    long e;
    double m = mpz_get_d_2exp(&e, z);
    return (double)e + log2(m);
}

static double u128_log2(u128 v)
{
    return log2((double)(u64)(v >> 64) * 18446744073709551616.0 + (double)(u64)v);
}

/* --- small modular arithmetic --- */

/* a mod q for a < 2^32, with fm = floor((2^64-1)/q) + 1 (Lemire et al.). */
static inline u32 fastmod_u32(u32 a, u64 fm, u32 q)
{
    u64 low = fm * a;
    return (u32)(((u128)low * q) >> 64);
}

static u32 invmod_u32(u32 a, u32 q)
{
    int64_t t = 0, nt = 1, r = q, nr = a % q;
    while (nr) {
        int64_t k = r / nr, tmp;
        tmp = t - k * nt; t = nt; nt = tmp;
        tmp = r - k * nr; r = nr; nr = tmp;
    }
    if (r != 1) die("internal: %u has no inverse mod %u", a, q);
    return (u32)(t < 0 ? t + q : t);
}

static inline u32 mod_u128(u128 v, u32 q) { return (u32)(v % q); }

/* --- primes up to SIEVE_LIMIT_MAX --- */

static u32 *g_primes;
static u32 g_nprimes;

static void init_primes(void)
{
    const u32 lim = SIEVE_LIMIT_MAX + 1000;
    u8 *comp = xcalloc(lim + 1, 1);
    g_primes = xmalloc(sizeof(u32) * (lim / 2 + 16));
    g_nprimes = 0;
    for (u32 i = 2; i <= lim; i++) {
        if (comp[i]) continue;
        g_primes[g_nprimes++] = i;
        for (u64 j = (u64)i * i; j <= lim; j += i) comp[j] = 1;
    }
    free(comp);
}

/* --- random numbers: xoshiro256** seeded by splitmix64 --- */

static u64 splitmix64(u64 *x)
{
    u64 z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline u64 rotl64(u64 x, int k) { return (x << k) | (x >> (64 - k)); }

static u64 rng_next(u64 s[4])
{
    u64 r = rotl64(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl64(s[3], 45);
    return r;
}

static u64 rng_below(u64 s[4], u64 n) { return (u64)(((u128)rng_next(s) * n) >> 64); }
static double rng_unit(u64 s[4]) { return (double)(rng_next(s) >> 11) * 0x1.0p-53; }

/* ======================================================================
 * Primality
 * ====================================================================== */

/*
 * Montgomery reduction with R = 2^128 for an odd modulus n < 2^127.
 * Input: the 256-bit value r3:r2:r1:r0 < n * 2^128. Output: value * R^-1 mod n.
 * ninv = -n^-1 mod 2^64. Two word-steps; the result is < 2n before the
 * final subtraction because n < 2^127.
 */
static inline u128 mont_reduce(u64 r0, u64 r1, u64 r2, u64 r3,
                               u64 n0, u64 n1, u64 ninv, u128 n)
{
    u128 t;
    u64 c, m;
    m = r0 * ninv;
    t = (u128)m * n0 + r0;          c = (u64)(t >> 64);
    t = (u128)m * n1 + r1 + c;      r1 = (u64)t; c = (u64)(t >> 64);
    t = (u128)r2 + c;               r2 = (u64)t; r3 += (u64)(t >> 64);
    m = r1 * ninv;
    t = (u128)m * n0 + r1;          c = (u64)(t >> 64);
    t = (u128)m * n1 + r2 + c;      r2 = (u64)t; r3 += (u64)(t >> 64);
    u128 res = ((u128)r3 << 64) | r2;
    return res >= n ? res - n : res;
}

static inline u128 mont_sqr(u128 a, u64 n0, u64 n1, u64 ninv, u128 n)
{
    u64 a0 = (u64)a, a1 = (u64)(a >> 64);     /* a < 2^127, so a1 < 2^63 */
    u128 t, x;
    u64 r0, r1, r2, r3, c;
    t = (u128)a0 * a0;              r0 = (u64)t; c = (u64)(t >> 64);
    x = (u128)a0 * a1 * 2;          /* < 2^128 */
    t = (u128)(u64)x + c;           r1 = (u64)t; c = (u64)(t >> 64);
    t = (u128)a1 * a1 + (u64)(x >> 64) + c;
    r2 = (u64)t; r3 = (u64)(t >> 64);
    return mont_reduce(r0, r1, r2, r3, n0, n1, ninv, n);
}

/* Base-2 strong probable-prime test for odd n, 3 < n < 2^127. */
static bool prp2_u128(u128 n)
{
    u64 n0 = (u64)n, n1 = (u64)(n >> 64);
    u64 inv = n0;                               /* correct to 3 bits */
    for (int i = 0; i < 5; i++) inv *= 2 - n0 * inv;
    u64 ninv = (u64)0 - inv;
    u128 one = ((u128)0 - n) % n;               /* R mod n */
    u128 minus_one = n - one;                   /* Montgomery form of n-1 */

    u128 d = n - 1;
    int s = (u64)d ? __builtin_ctzll((u64)d) : 64 + __builtin_ctzll((u64)(d >> 64));
    d >>= s;
    int top = (d >> 64) ? 127 - __builtin_clzll((u64)(d >> 64)) : 63 - __builtin_clzll((u64)d);

    /* x = 2^d by left-to-right squaring; a set bit doubles x (x + x mod n). */
    u128 x = one + one;
    if (x >= n) x -= n;
    for (int i = top - 1; i >= 0; i--) {
        x = mont_sqr(x, n0, n1, ninv, n);
        if ((d >> i) & 1) {
            x += x;
            if (x >= n) x -= n;
        }
    }
    if (x == one || x == minus_one) return true;
    for (int i = 1; i < s; i++) {
        x = mont_sqr(x, n0, n1, ninv, n);
        if (x == minus_one) return true;
        if (x == one) return false;
    }
    return false;
}

typedef struct { mpz_t a, b, c; } scratch_t;

static void scratch_init(scratch_t *s) { mpz_inits(s->a, s->b, s->c, NULL); }
static void scratch_clear(scratch_t *s) { mpz_clears(s->a, s->b, s->c, NULL); }

/* Base-2 strong probable-prime test with GMP, for odd n > 3. */
static bool prp2_gmp(const mpz_t n, scratch_t *s)
{
    mpz_sub_ui(s->a, n, 1);                     /* n - 1 */
    mp_bitcnt_t e = mpz_scan1(s->a, 0);
    mpz_tdiv_q_2exp(s->b, s->a, e);             /* d */
    mpz_set_ui(s->c, 2);
    mpz_powm(s->c, s->c, s->b, n);
    if (mpz_cmp_ui(s->c, 1) == 0 || mpz_cmp(s->c, s->a) == 0) return true;
    for (mp_bitcnt_t i = 1; i < e; i++) {
        mpz_mul(s->c, s->c, s->c);
        mpz_mod(s->c, s->c, n);
        if (mpz_cmp(s->c, s->a) == 0) return true;
        if (mpz_cmp_ui(s->c, 1) == 0) return false;
    }
    return false;
}

/* Fast test used while searching: base-2 strong probable prime. */
static bool is_prp2(const mpz_t n, scratch_t *s)
{
    if (mpz_cmp_ui(n, 3) <= 0) return mpz_cmp_ui(n, 2) >= 0;
    if (mpz_even_p(n)) return false;
    if (mpz_sizeinbase(n, 2) <= 127) return prp2_u128(mpz_get_u128(n));
    return prp2_gmp(n, s);
}

/* Confirmation test used before anything is reported. */
static bool is_prime_gmp(const mpz_t n, scratch_t *s)
{
    (void)s;
    return mpz_probab_prime_p(n, 25) > 0;
}

typedef bool (*prime_fn)(const mpz_t n, scratch_t *s);

/* ======================================================================
 * Chains
 * ====================================================================== */

static inline void chain_next(mpz_t t, int kind)
{
    mpz_mul_2exp(t, t, 1);
    if (kind == 1) mpz_add_ui(t, t, 1);
    else mpz_sub_ui(t, t, 1);
}

/* Predecessor of x: (x-1)/2 (first kind) or (x+1)/2 (second kind).
 * Returns false when the predecessor cannot be prime (not an integer,
 * even and > 2, or < 2). */
static bool chain_pred(mpz_t out, const mpz_t x, int kind)
{
    if (kind == 1) mpz_sub_ui(out, x, 1);
    else mpz_add_ui(out, x, 1);
    if (mpz_odd_p(out)) return false;
    mpz_tdiv_q_2exp(out, out, 1);
    if (mpz_cmp_ui(out, 2) < 0) return false;
    return mpz_cmp_ui(out, 2) == 0 || mpz_odd_p(out);
}

/* Number of consecutive primes t_0, t_1, ... starting at `start`. */
static int chain_forward(const mpz_t start, int kind, prime_fn isp, scratch_t *s, mpz_t tmp)
{
    int len = 0;
    mpz_set(tmp, start);
    while (len < MAX_CHAIN && isp(tmp, s)) {
        len++;
        chain_next(tmp, kind);
    }
    return len;
}

/* Walks back from x while the predecessor is prime. Sets root, returns the
 * number of steps taken (0 when x itself is a root). */
static int chain_back(mpz_t root, const mpz_t x, int kind, prime_fn isp, scratch_t *s, mpz_t tmp)
{
    int k = 0;
    mpz_set(root, x);
    while (k < MAX_CHAIN && chain_pred(tmp, root, kind) && isp(tmp, s)) {
        mpz_set(root, tmp);
        k++;
    }
    return k;
}

/* Residues x mod q for which q divides one of the first `depth` terms of a
 * chain started at p = x. Sets forbidden[x] and returns how many there are.
 * q = 2: only p even is excluded (every later term is odd). */
static u32 forbidden_residues(u32 q, int kind, int depth, u8 *forbidden)
{
    memset(forbidden, 0, q);
    if (q == 2) {
        forbidden[0] = 1;
        return 1;
    }
    u32 inv2 = (q + 1) / 2, x = 1, n = 0;       /* x = 2^-i mod q */
    for (int i = 0; i < depth; i++) {
        u32 f = (kind == 1) ? (x + q - 1) % q : (1 + q - x) % q;
        if (!forbidden[f]) {
            forbidden[f] = 1;
            n++;
        }
        x = (u32)((u64)x * inv2 % q);
    }
    return n;
}

/* ======================================================================
 * Engine: lattice and sieve tables (read-only once built)
 * ====================================================================== */

typedef struct {
    int kind;
    int depth;
    u32 sieve_limit;
    u32 stamp_limit;

    /* lattice M = 2*3*...*lat_max */
    u32 lat_max;
    int nlat;
    u32 lat_p[MAX_LAT];
    u32 lat_cnt[MAX_LAT];
    u32 lat_res[MAX_LAT][LATTICE_PRIME_CAP];
    u128 M;
    mpz_t Mz;

    /* digits. The inner digit spans the lines of a group. Digits with more
     * than one residue ("variable") number the groups in mixed radix.
     * Digits with a single residue are folded into Dconst. D values are
     * residue * CRT basis element, reduced mod M. */
    int inner;
    u32 n_inner;
    u128 Dinner[LATTICE_PRIME_CAP];
    int nvar;
    int var_lat[MAX_LAT];
    u32 var_cnt[MAX_LAT];
    u32 var_row[MAX_LAT];
    u128 Dvar[MAX_LAT][LATTICE_PRIME_CAP];
    u128 Dconst;
    u64 ngroups;            /* groups, or 0 if more than 2^62: then only a
                             * hunt can run, drawing digits at random     */
    double lgroups;         /* log2 of the number of groups              */

    /* sieve primes lat_max < q <= sieve_limit; the first nstamp are stamped */
    u32 nsp;
    u32 nstamp;
    u32 *q;
    u64 *fm;
    u32 *inv64;             /* 64^-1 mod q (stamped primes)              */
    size_t *pat_off;        /* start of each prime's pattern in pat[]    */
    u64 *pat;               /* stamped: q keep-words; listed: bad bits   */
    /* d = (D mod q) * M^-1 mod q for every D value, per sieve prime */
    u32 *d_const;           /* [nsp]                                     */
    u32 *d_var;             /* [sum of var_cnt][nsp]                     */
    u32 *d_inner;           /* [n_inner][nsp]                            */
} engine_t;

static engine_t g_eng;

static inline u32 d_value(u128 D, u32 q, u32 minv)
{
    return (u32)((u64)mod_u128(D, q) * minv % q);
}

static void engine_free(engine_t *E)
{
    mpz_clear(E->Mz);
    free(E->q); free(E->fm); free(E->inv64); free(E->pat_off); free(E->pat);
    free(E->d_const); free(E->d_var); free(E->d_inner);
    memset(E, 0, sizeof *E);
}

static void engine_init(engine_t *E, int kind, int depth, u32 lat_max,
                        u32 sieve_limit, u32 stamp_limit)
{
    memset(E, 0, sizeof *E);
    mpz_init(E->Mz);
    E->kind = kind;
    E->depth = depth;
    E->lat_max = lat_max;
    E->sieve_limit = sieve_limit;
    E->stamp_limit = stamp_limit;

    u8 *forb = xmalloc(sieve_limit + 1);
    u8 *bad = xmalloc(sieve_limit + 1);

    /* 1. Lattice primes and their allowed residues. */
    E->M = 1;
    for (u32 i = 0; i < g_nprimes && g_primes[i] <= lat_max; i++) {
        u32 p = g_primes[i];
        int j = E->nlat++;
        E->lat_p[j] = p;
        forbidden_residues(p, kind, depth, forb);
        u32 c = 0;
        for (u32 x = 0; x < p; x++)
            if (!forb[x]) E->lat_res[j][c++] = x;
        E->lat_cnt[j] = c;
        E->M *= p;
    }
    mpz_set_u128(E->Mz, E->M);

    /* 2. CRT digits: D[j][k] = res[j][k] * e_j mod M, with e_j = 1 mod p_j
     *    and 0 mod the other lattice primes. */
    static u128 D[MAX_LAT][LATTICE_PRIME_CAP];
    mpz_t Mj, inv, ej, t, pz;
    mpz_inits(Mj, inv, ej, t, pz, NULL);
    for (int j = 0; j < E->nlat; j++) {
        mpz_set_ui(pz, E->lat_p[j]);
        mpz_divexact_ui(Mj, E->Mz, E->lat_p[j]);
        if (!mpz_invert(inv, Mj, pz)) mpz_set_ui(inv, 0);     /* p_j = M: e = 1 */
        if (E->nlat == 1) mpz_set_ui(ej, 1);
        else {
            mpz_mul(ej, Mj, inv);
            mpz_mod(ej, ej, E->Mz);
        }
        for (u32 k = 0; k < E->lat_cnt[j]; k++) {
            mpz_mul_ui(t, ej, E->lat_res[j][k]);
            mpz_mod(t, t, E->Mz);
            D[j][k] = mpz_get_u128(t);
        }
    }
    mpz_clears(Mj, inv, ej, t, pz, NULL);

    /* 3. Digit roles. */
    int inner = 0;
    for (int j = 1; j < E->nlat; j++)
        if (E->lat_cnt[j] >= E->lat_cnt[inner]) inner = j;
    E->inner = inner;
    E->n_inner = E->lat_cnt[inner];
    for (u32 k = 0; k < E->n_inner; k++) E->Dinner[k] = D[inner][k];
    E->Dconst = 0;
    E->ngroups = 1;
    u32 var_rows = 0;
    for (int j = 0; j < E->nlat; j++) {
        if (j == inner) continue;
        if (E->lat_cnt[j] == 1) {
            E->Dconst += D[j][0];
            if (E->Dconst >= E->M) E->Dconst -= E->M;
            continue;
        }
        int v = E->nvar++;
        E->var_lat[v] = j;
        E->var_cnt[v] = E->lat_cnt[j];
        E->var_row[v] = var_rows;
        var_rows += E->lat_cnt[j];
        for (u32 k = 0; k < E->lat_cnt[j]; k++) E->Dvar[v][k] = D[j][k];
        E->lgroups += log2((double)E->lat_cnt[j]);
        if (E->ngroups && E->ngroups <= (UINT64_C(1) << 62) / E->lat_cnt[j])
            E->ngroups *= E->lat_cnt[j];
        else
            E->ngroups = 0;                     /* too many to number */
    }

    /* 4. Sieve primes. */
    u32 first = 0;
    while (first < g_nprimes && g_primes[first] <= lat_max) first++;
    u32 last = first;
    while (last < g_nprimes && g_primes[last] <= sieve_limit) last++;
    E->nsp = last - first;
    E->q = xmalloc(sizeof(u32) * E->nsp);
    E->fm = xmalloc(sizeof(u64) * E->nsp);
    E->inv64 = xcalloc(E->nsp, sizeof(u32));
    E->pat_off = xmalloc(sizeof(size_t) * (E->nsp + 1));
    E->nstamp = 0;
    size_t words = 0;
    for (u32 i = 0; i < E->nsp; i++) {
        u32 q = g_primes[first + i];
        E->q[i] = q;
        E->fm[i] = UINT64_MAX / q + 1;
        E->pat_off[i] = words;
        if (q <= stamp_limit) {
            E->nstamp = i + 1;
            words += q;                         /* q words: period of 64q bits */
        } else {
            words += ((q - 1) >> 6) + 2;        /* q + 64 bits and a guard word */
        }
    }
    E->pat_off[E->nsp] = words;
    E->pat = xmalloc64(sizeof(u64) * words);
    E->d_const = xmalloc(sizeof(u32) * E->nsp);
    E->d_var = xmalloc(sizeof(u32) * (size_t)(var_rows ? var_rows : 1) * E->nsp);
    E->d_inner = xmalloc(sizeof(u32) * (size_t)E->n_inner * E->nsp);

    for (u32 i = 0; i < E->nsp; i++) {
        u32 q = E->q[i];
        u32 minv = invmod_u32(mod_u128(E->M, q), q);
        forbidden_residues(q, kind, depth, forb);
        /* bad[y] = 1: Q-offset residues y with (y * M) mod q forbidden,
         * i.e. y = f * M^-1 for a forbidden residue f. */
        memset(bad, 0, q);
        for (u32 f = 0; f < q; f++)
            if (forb[f]) bad[(u64)f * minv % q] = 1;
        u64 *pat = E->pat + E->pat_off[i];
        if (i < E->nstamp) {
            /* Keep-mask of the periodic pattern: word k holds positions
             * 64k .. 64k+63, bit b clear when (64k + b) mod q is bad. */
            E->inv64[i] = invmod_u32(64 % q, q);
            for (u32 k = 0; k < q; k++) pat[k] = ~UINT64_C(0);
            for (u32 y = 0; y < q; y++) {
                if (!bad[y]) continue;
                for (u64 pos = y; pos < (u64)64 * q; pos += q)
                    pat[pos >> 6] &= ~(UINT64_C(1) << (pos & 63));
            }
        } else {
            /* Bad-bit map over q + 64 positions, read as 64-bit windows. */
            u32 nw = ((q - 1) >> 6) + 2;
            memset(pat, 0, sizeof(u64) * nw);
            for (u32 y = 0; y < q; y++) {
                if (!bad[y]) continue;
                for (u64 pos = y; pos < (u64)64 * nw; pos += q)
                    pat[pos >> 6] |= UINT64_C(1) << (pos & 63);
            }
        }
        E->d_const[i] = d_value(E->Dconst, q, minv);
        for (u32 k = 0; k < E->n_inner; k++)
            E->d_inner[(size_t)k * E->nsp + i] = d_value(E->Dinner[k], q, minv);
        for (int v = 0; v < E->nvar; v++)
            for (u32 k = 0; k < E->var_cnt[v]; k++)
                E->d_var[(size_t)(E->var_row[v] + k) * E->nsp + i] =
                    d_value(E->Dvar[v][k], q, minv);
    }
    free(forb);
    free(bad);
}

/* The digits of group number g: mixed radix, first variable digit lowest. */
static void group_digits(const engine_t *E, u64 g, u32 *dig)
{
    for (int v = 0; v < E->nvar; v++) {
        dig[v] = (u32)(g % E->var_cnt[v]);
        g /= E->var_cnt[v];
    }
}

/* The digits of a group drawn uniformly at random. A hunt draws groups this
 * way, so it needs no group numbers and works with any number of groups. */
static void random_digits(const engine_t *E, u64 rng[4], u32 *dig)
{
    for (int v = 0; v < E->nvar; v++) dig[v] = (u32)rng_below(rng, E->var_cnt[v]);
}

/* Start of line k of the group with digits dig. */
static u128 engine_line(const engine_t *E, const u32 *dig, u32 k)
{
    u128 a = E->Dconst;
    for (int v = 0; v < E->nvar; v++) {
        a += E->Dvar[v][dig[v]];
        if (a >= E->M) a -= E->M;
    }
    a += E->Dinner[k];
    if (a >= E->M) a -= E->M;
    return a;
}

/* ======================================================================
 * Ranges
 * ====================================================================== */

typedef struct {
    int bits;
    mpz_t lo, hi;           /* inclusive                                  */
    mpz_t P0;               /* floor(lo / M) * M                          */
    u128 rem;               /* lo - P0                (< M)               */
    u128 hrem;              /* hi mod M               (< M)               */
    u64 nq;                 /* positions of a full line: Hb - Qb + 1      */
    u64 segq;               /* positions per segment (multiple of 64)     */
    u64 nseg;
    u64 nunits;             /* ngroups * nseg, or 0 if >= 2^62 (hunt only) */
    bool narrow;            /* hi < 2^127: p fits in 128 bits            */
    u128 P0_128;
    u32 *qb_mod;            /* floor(lo / M) mod q, per sieve prime       */
    u32 *segq_mod;          /* segq mod q, per sieve prime                */
    double pick;            /* hunt: cumulative probability               */
} range_t;

static void range_free(range_t *R)
{
    mpz_clears(R->lo, R->hi, R->P0, NULL);
    free(R->qb_mod);
    free(R->segq_mod);
}

/* Prepares a range for the current engine. Returns NULL or an error text. */
static const char *range_init(range_t *R, const engine_t *E, int bits,
                              const mpz_t lo, const mpz_t hi, u32 seg_words)
{
    static char err[256];
    memset(R, 0, sizeof *R);
    mpz_inits(R->lo, R->hi, R->P0, NULL);
    mpz_set(R->lo, lo);
    mpz_set(R->hi, hi);
    R->bits = bits;
    if (mpz_cmp_ui(lo, E->sieve_limit) <= 0) {
        snprintf(err, sizeof err, "range start must exceed the sieve limit %u", E->sieve_limit);
        return err;
    }
    mpz_t Qb, Hb, t;
    mpz_inits(Qb, Hb, t, NULL);
    mpz_fdiv_qr(Qb, t, lo, E->Mz);
    R->rem = mpz_get_u128(t);
    mpz_fdiv_qr(Hb, t, hi, E->Mz);
    R->hrem = mpz_get_u128(t);
    mpz_sub(t, Hb, Qb);
    mpz_add_ui(t, t, 1);
    if (mpz_sizeinbase(t, 2) > NQ_BITS_MAX) {
        mpz_clears(Qb, Hb, t, NULL);
        snprintf(err, sizeof err, "range too large for the lattice (more than 2^%d positions per line); "
                 "narrow it with --prefix", NQ_BITS_MAX);
        return err;
    }
    R->nq = mpz_get_ui(t);
    mpz_mul(R->P0, Qb, E->Mz);
    R->narrow = mpz_sizeinbase(hi, 2) <= 127;
    if (R->narrow) R->P0_128 = mpz_get_u128(R->P0);

    u64 segmax = (u64)64 * seg_words;
    u64 nseg = (R->nq + segmax - 1) / segmax;
    u64 segq = (R->nq + nseg - 1) / nseg;
    segq = (segq + 63) & ~(u64)63;
    R->segq = segq;
    R->nseg = (R->nq + segq - 1) / segq;
    u128 units = (u128)E->ngroups * R->nseg;
    R->nunits = units < ((u128)1 << 62) ? (u64)units : 0;     /* 0: too many to number */
    R->qb_mod = xmalloc(sizeof(u32) * (E->nsp ? E->nsp : 1));
    R->segq_mod = xmalloc(sizeof(u32) * (E->nsp ? E->nsp : 1));
    for (u32 i = 0; i < E->nsp; i++) {
        R->qb_mod[i] = (u32)mpz_fdiv_ui(Qb, E->q[i]);
        R->segq_mod[i] = (u32)(segq % E->q[i]);
    }
    mpz_clears(Qb, Hb, t, NULL);
    return NULL;
}

/* Range of a band and an optional prefix "0b1...", as in the v34 engine:
 * [prefix * 2^(bits-pb), (prefix+1) * 2^(bits-pb) - 1] within the band. */
static const char *band_bounds(int bits, const char *prefix, mpz_t lo, mpz_t hi, int *pbits)
{
    static char err[256];
    mpz_t bmin, bmax;
    mpz_inits(bmin, bmax, NULL);
    mpz_setbit(bmin, (mp_bitcnt_t)(bits - 1));
    mpz_set_ui(bmax, 0);
    mpz_setbit(bmax, (mp_bitcnt_t)bits);
    mpz_sub_ui(bmax, bmax, 1);
    *pbits = 0;
    if (!prefix) {
        mpz_set(lo, bmin);
        mpz_set(hi, bmax);
    } else {
        if (strncmp(prefix, "0b", 2) != 0 || prefix[2] != '1') {
            mpz_clears(bmin, bmax, NULL);
            snprintf(err, sizeof err, "--prefix must look like 0b1... (binary, leading 1)");
            return err;
        }
        mpz_t v;
        mpz_init(v);
        int n = 0;
        for (const char *c = prefix + 2; *c; c++) {
            if (*c != '0' && *c != '1') {
                mpz_clears(v, bmin, bmax, NULL);
                snprintf(err, sizeof err, "--prefix has a non-binary digit");
                return err;
            }
            mpz_mul_2exp(v, v, 1);
            if (*c == '1') mpz_add_ui(v, v, 1);
            n++;
        }
        if (n > bits) {
            mpz_clears(v, bmin, bmax, NULL);
            snprintf(err, sizeof err, "--prefix has %d bits, more than --bits %d", n, bits);
            return err;
        }
        mpz_mul_2exp(lo, v, (mp_bitcnt_t)(bits - n));
        mpz_add_ui(v, v, 1);
        mpz_mul_2exp(hi, v, (mp_bitcnt_t)(bits - n));
        mpz_sub_ui(hi, hi, 1);
        if (mpz_cmp(lo, bmin) < 0) mpz_set(lo, bmin);
        if (mpz_cmp(hi, bmax) > 0) mpz_set(hi, bmax);
        mpz_clear(v);
        *pbits = n;
    }
    mpz_clears(bmin, bmax, NULL);
    return NULL;
}

/*
 * Chooses the lattice M = P#. P is valid when the largest range has at most
 * 2^62 positions per line and, for a sweep, the work units (groups times
 * segments) can be numbered in 62 bits; a hunt numbers nothing. Among valid
 * P <= cap the largest one whose lines keep at least 2^min_line_bits
 * positions in the smallest range is taken; if none keeps that, the smallest
 * valid P (the longest lines). Returns 0 when no P is valid.
 *
 * A larger P removes more positions (only the admissible residues of P stay)
 * but costs a fixed setup per line: every sieving prime needs its start
 * offset. Measured on complete sweeps, lines of 2^14 positions or more keep
 * that setup small; shorter lines make a sweep slower (default 14).
 */
static u32 choose_lattice(const mpz_t span_min, const mpz_t span_max, u32 cap, double min_line_bits,
                          int kind, int depth, u32 seg_words, bool sweep)
{
    u32 best = 0, smallest_valid = 0;
    double lmin = mpz_log2(span_min);
    double llines = 0, linner = 0;      /* log2 of all lines, and of the largest digit */
    u8 forb[LATTICE_PRIME_CAP + 1];
    mpz_t M, nq;
    mpz_inits(M, nq, NULL);
    mpz_set_ui(M, 1);
    for (u32 i = 0; i < g_nprimes && g_primes[i] <= cap; i++) {
        u32 p = g_primes[i];
        mpz_mul_ui(M, M, p);
        double lc = log2((double)(p - forbidden_residues(p, kind, depth, forb)));
        llines += lc;
        if (lc > linner) linner = lc;
        mpz_fdiv_q(nq, span_max, M);
        mpz_add_ui(nq, nq, 2);
        if (mpz_sizeinbase(nq, 2) > NQ_BITS_MAX) continue;
        double lgroups = llines - linner;
        double lseg = mpz_log2(nq) - log2(64.0 * seg_words);
        if (lseg < 0) lseg = 0;
        if (sweep && lgroups + lseg > 61) continue;    /* a sweep numbers its units */
        if (!smallest_valid) smallest_valid = p;
        if (lmin - mpz_log2(M) >= min_line_bits) best = p;
    }
    mpz_clears(M, nq, NULL);
    return best ? best : smallest_valid;
}

/* ======================================================================
 * Run configuration and shared state
 * ====================================================================== */

typedef struct {
    int kind;
    int bits, bits_min, bits_max;
    const char *prefix;
    int target, depth, log_min;
    int threads;
    bool sequential;
    const char *checkpoint;
    bool resume;
    double ckpt_interval;
    const char *output;
    bool quiet;
    double report;
    bool sieve_only;
    u32 sieve_limit, stamp_limit, seg_words, lattice_cap;
    double min_line_bits;
    double time_limit;
    u64 seed;
    bool seed_set;
    bool log_set;
    bool uniform_bands;
} config_t;

static config_t C;
static range_t *g_ranges;
static int g_nranges;

static atomic_bool g_stop;
static volatile sig_atomic_t g_signal;
static _Atomic u64 g_next_unit;
static u64 g_total_units, g_batch, g_resume_from;
static atomic_int g_running;

static pthread_mutex_t g_out_lock = PTHREAD_MUTEX_INITIALIZER;
static FILE *g_out;
static u64 g_found_by_len[2 * MAX_CHAIN + 1];
static u64 g_found_total;
static int g_best_len;
static atomic_bool g_io_failed;         /* an output or checkpoint write failed */
static char *g_out_path;                /* absolute path of a regular -o file   */
static char *g_head;                    /* output header up to " started="      */
static bool g_out_regular;              /* the output is a regular file         */
static u64 g_out_size, g_out_hash;      /* bytes in it, and their FNV-1a hash   */
static u64 g_saved;                     /* find records written to it           */

/* Sweep finds wait here until every unit before theirs is finished: the file
 * gets them in unit order, so a checkpoint can record how much of the file
 * belongs to the finished units. */
typedef struct { u64 unit, seq; char *line; } pending_t;
static pending_t *g_pend;
static size_t g_npend, g_cap_pend;
static u64 g_pend_seq;

/* --test collects reports in memory instead of printing them. */
typedef struct { char *hex; int len; } find_t;
static bool g_collect;
static find_t *g_finds;
static int g_nfinds, g_cap_finds;

/* ======================================================================
 * Workers
 * ====================================================================== */

typedef struct {
    int id;
    pthread_t thread;
    u64 *alive;             /* bit per Q position of the current segment */
    u32 *list;              /* indices of non-zero alive words           */
    u32 *cpref;             /* group offsets  a_prefix * M^-1 mod q      */
    u32 *qs;                /* segment offsets (Qb + s*segq) mod q       */
    u32 *c0, *c1;           /* unit offsets, and the same minus 1        */
    bool have_group;
    u64 group;
    u128 a_prefix;
    const range_t *qs_range;
    u64 qs_seg;
    bool have_qs;
    u64 rng[4];
    mpz_t p, r, t;
    scratch_t sc;
    u64 units, qpoints, survivors, prps;                    /* own counters   */
    _Atomic u64 pub_units, pub_qpoints, pub_survivors, pub_prps;
    _Atomic u64 inflight;   /* sweep: lowest unit this thread may not have finished */
    u64 unit;               /* sweep: the unit whose candidates it analyses */
} worker_t;

static worker_t *g_workers;
static int g_nworkers;

static void worker_init(worker_t *w, int id)
{
    memset(w, 0, sizeof *w);
    w->id = id;
    u32 n = g_eng.nsp ? g_eng.nsp : 1;
    w->alive = xmalloc64(sizeof(u64) * C.seg_words);
    w->list = xmalloc64(sizeof(u32) * C.seg_words);
    w->cpref = xmalloc64(sizeof(u32) * n);
    w->qs = xmalloc64(sizeof(u32) * n);
    w->c0 = xmalloc64(sizeof(u32) * n);
    w->c1 = xmalloc64(sizeof(u32) * n);
    mpz_inits(w->p, w->r, w->t, NULL);
    scratch_init(&w->sc);
    u64 x = C.seed + 0x632be59bd9b4e019ULL * (u64)(id + 1);
    for (int i = 0; i < 4; i++) w->rng[i] = splitmix64(&x);
    atomic_store(&w->inflight, UINT64_MAX);
}

static void worker_free(worker_t *w)
{
    free(w->alive); free(w->list); free(w->cpref); free(w->qs); free(w->c0); free(w->c1);
    mpz_clears(w->p, w->r, w->t, NULL);
    scratch_clear(&w->sc);
}

static void worker_publish(worker_t *w)
{
    atomic_store_explicit(&w->pub_units, w->units, memory_order_relaxed);
    atomic_store_explicit(&w->pub_qpoints, w->qpoints, memory_order_relaxed);
    atomic_store_explicit(&w->pub_survivors, w->survivors, memory_order_relaxed);
    atomic_store_explicit(&w->pub_prps, w->prps, memory_order_relaxed);
}

/* --- output file --- */

#define FNV_INIT 0xcbf29ce484222325ULL

/* FNV-1a, 64 bits: it detects a changed or damaged part of a file. */
static u64 fnv1a(u64 h, const void *data, size_t n)
{
    const unsigned char *b = (const unsigned char *)data;
    for (size_t i = 0; i < n; i++) {
        h ^= b[i];
        h *= 0x100000001b3ULL;
    }
    return h;
}

/* Records the first failed output or checkpoint write, prints msg and stops
 * the search. */
static void io_stop(const char *msg)
{
    if (!atomic_exchange(&g_io_failed, true)) fprintf(stderr, "\nERROR: %s\n", msg);
    atomic_store(&g_stop, true);
}

static void io_fail(const char *what, const char *path)
{
    const int e = errno;
    char *m = xsprintf("%s %s: %s; stopping, the checkpoint is not advanced", what, path, strerror(e));
    io_stop(m);
    free(m);
}

/* As io_fail(), for a failure that errno does not describe. */
static void io_fail_text(const char *msg)
{
    char *m = xsprintf("%s; stopping, the checkpoint is not advanced", msg);
    io_stop(m);
    free(m);
}

/* The output helpers run under g_out_lock (or before the workers start).
 * out_puts keeps the size and the hash of the file up to date. */
static void out_puts(const char *str)
{
    if (atomic_load(&g_io_failed)) return;
    const size_t n = strlen(str);
    if (fputs(str, g_out) == EOF) {
        io_fail("cannot write", C.output);
        return;
    }
    g_out_size += n;
    g_out_hash = fnv1a(g_out_hash, str, n);
}

static void out_flush(void)
{
    if (!atomic_load(&g_io_failed) && fflush(g_out) != 0) io_fail("cannot write", C.output);
}

/* Flushes the output to the disk. Every error counts for a regular file;
 * devices and pipes that cannot sync pass. */
static bool out_sync(void)
{
    out_flush();
    if (!atomic_load(&g_io_failed) && fsync(fileno(g_out)) != 0
        && (g_out_regular || (errno != EINVAL && errno != ENOTSUP && errno != EROFS)))
        io_fail("cannot sync", C.output);
    return !atomic_load(&g_io_failed);
}

static int pending_cmp(const void *x, const void *y)
{
    const pending_t *a = (const pending_t *)x, *b = (const pending_t *)y;
    if (a->unit != b->unit) return a->unit < b->unit ? -1 : 1;
    return a->seq < b->seq ? -1 : a->seq > b->seq;
}

/* Writes the waiting finds of every unit below lw, in unit order. */
static void commit_finds(u64 lw)
{
    pthread_mutex_lock(&g_out_lock);
    size_t k = 0;
    for (size_t i = 0; i < g_npend; i++)
        if (g_pend[i].unit < lw) {
            const pending_t t = g_pend[k];
            g_pend[k++] = g_pend[i];
            g_pend[i] = t;
        }
    if (k) {
        qsort(g_pend, k, sizeof *g_pend, pending_cmp);
        for (size_t i = 0; i < k; i++) {
            out_puts(g_pend[i].line);
            g_saved += !atomic_load(&g_io_failed);
            free(g_pend[i].line);
        }
        memmove(g_pend, g_pend + k, (g_npend - k) * sizeof *g_pend);
        g_npend -= k;
        out_flush();
    }
    pthread_mutex_unlock(&g_out_lock);
}

/* Drops the finds of unfinished units: a resumed sweep does them again. */
static void drop_pending(void)
{
    for (size_t i = 0; i < g_npend; i++) free(g_pend[i].line);
    free(g_pend);
    g_pend = NULL;
    g_npend = g_cap_pend = 0;
}

/* --- reporting --- */

static void report_chain(worker_t *w, const range_t *R, const mpz_t root, int len, bool from_root)
{
    char kc = g_eng.kind == 1 ? 'a' : 'b';
    char *hex = mpz_get_str(NULL, 16, root);
    bool below = mpz_cmp(root, R->lo) < 0;
    pthread_mutex_lock(&g_out_lock);
    g_found_total++;
    g_found_by_len[len]++;
    if (len > g_best_len) g_best_len = len;
    if (g_collect) {
        if (g_nfinds == g_cap_finds) {
            g_cap_finds = g_cap_finds ? 2 * g_cap_finds : 64;
            g_finds = realloc(g_finds, sizeof(find_t) * (size_t)g_cap_finds);
            if (!g_finds) die("out of memory");
        }
        g_finds[g_nfinds].hex = strdup(hex);
        g_finds[g_nfinds].len = len;
        g_nfinds++;
    } else {
        if (g_out) {
            char *line = xsprintf("CC%d%c 0x%s\n", len, kc, hex);
            if (C.sequential) {             /* commit_finds() writes it */
                if (g_npend == g_cap_pend) {
                    g_cap_pend = g_cap_pend ? 2 * g_cap_pend : 256;
                    g_pend = (pending_t *)realloc(g_pend, sizeof(pending_t) * g_cap_pend);
                    if (!g_pend) die("out of memory");
                }
                pending_t *e = &g_pend[g_npend++];
                e->unit = w->unit;
                e->seq = g_pend_seq++;
                e->line = line;
            } else {
                out_puts(line);
                out_flush();
                g_saved += !atomic_load(&g_io_failed);
                free(line);
            }
        }
        if (from_root)
            printf("  [T%d] CC%d%c 0x%s\n", w->id, len, kc, hex);
        else
            printf("  [T%d] [NON-ROOT] CC%d%c elem, root: 0x%s%s\n", w->id, len, kc, hex,
                   below ? " (below range)" : "");
        fflush(stdout);
        if (len >= C.target)
            fprintf(stderr, "\n*** CRITICAL FIND: CC%d%c root=0x%s [T%d] ***\n", len, kc, hex, w->id);
    }
    pthread_mutex_unlock(&g_out_lock);
    free(hex);
}

/*
 * Chain analysis of a candidate p (in w->p) that passed the base-2 test.
 *
 * Sweep mode reports each chain once. A non-root candidate p (its
 * predecessor is prime) is skipped when another candidate in the range is
 * certain to report the same chain:
 *   - the root r is in the range and the chain has >= depth terms: r is
 *     itself a candidate and survives the sieve; or
 *   - the predecessor of p is in the range and has >= depth terms: it is a
 *     candidate, and by induction the smallest such member reports.
 * Chains shorter than the depth ("by-catch") are reported when seen, which
 * can repeat a root; the earlier engines repeat them too.
 */
static void analyze_candidate(worker_t *w, const range_t *R)
{
    const int kind = g_eng.kind;
    scratch_t *sc = &w->sc;

    /* Fast pass with the base-2 test. */
    mpz_set(w->t, w->p);
    int L = 1;
    for (;;) {
        chain_next(w->t, kind);
        if (L >= MAX_CHAIN || !is_prp2(w->t, sc)) break;
        L++;
    }
    int k = chain_back(w->r, w->p, kind, is_prp2, sc, w->t);
    if (L + k < C.log_min) return;

    /* Confirmation with mpz_probab_prime_p before any decision. */
    if (!is_prime_gmp(w->p, sc)) return;
    L = chain_forward(w->p, kind, is_prime_gmp, sc, w->t);
    k = chain_back(w->r, w->p, kind, is_prime_gmp, sc, w->t);
    int full = L + k;
    if (full < C.log_min) return;

    if (C.sequential && k > 0) {
        if (mpz_cmp(w->r, R->lo) >= 0 && full >= g_eng.depth) return;
        chain_pred(w->t, w->p, kind);           /* prime, since k > 0 */
        if (mpz_cmp(w->t, R->lo) >= 0 && L + 1 >= g_eng.depth) return;
    }
    report_chain(w, R, w->r, full, k == 0);
}

static void test_candidate(worker_t *w, const range_t *R, u128 a, u64 Q)
{
    w->survivors++;
    if (C.sieve_only) return;
    if (R->narrow) {
        u128 p = R->P0_128 + a + (u128)Q * g_eng.M;
        if (!prp2_u128(p)) return;
        mpz_set_u128(w->p, p);
    } else {
        mpz_set_u128(w->p, a);
        mpz_addmul_ui(w->p, g_eng.Mz, (unsigned long)Q);
        mpz_add(w->p, w->p, R->P0);
        if (!prp2_gmp(w->p, &w->sc)) return;
    }
    w->prps++;
    analyze_candidate(w, R);
}

/* --- sieve of one line over one segment --- */

static inline void and_run(u64 *restrict dst, const u64 *restrict src, u32 n)
{
    for (u32 i = 0; i < n; i++) dst[i] &= src[i];
}

static inline void copy_run(u64 *restrict dst, const u64 *restrict src, u32 n)
{
    for (u32 i = 0; i < n; i++) dst[i] = src[i];
}

/*
 * Sieves positions [lo_i, hi_i) of the current segment for one line.
 * base[i] + dl[i] (mod q) is the line's offset for sieve prime i: position
 * x is bad when (offset + x) mod q is a bad residue. Leaves the surviving
 * bits in w->alive and the non-zero word indices in w->list; returns their
 * number.
 */
static u32 sieve_line(worker_t *w, const u32 *base, const u32 *dl, u32 lo_i, u32 hi_i)
{
    const engine_t *E = &g_eng;
    u64 *alive = w->alive;
    u32 *list = w->list;
    const u32 nw = (hi_i + 63) >> 6;

    /* Phase 1: stamp periodic keep-masks. Word j of the line uses pattern
     * word (k0 + j) mod q with k0 = offset * 64^-1 mod q. */
    if (E->nstamp == 0) {
        for (u32 j = 0; j < nw; j++) alive[j] = ~UINT64_C(0);
    }
    for (u32 i = 0; i < E->nstamp; i++) {
        const u32 q = E->q[i];
        u32 off = base[i] + dl[i];
        if (off >= q) off -= q;
        u32 k = q < 65536 ? fastmod_u32(off * E->inv64[i], E->fm[i], q)
                          : (u32)((u64)off * E->inv64[i] % q);
        const u64 *pat = E->pat + E->pat_off[i];
        for (u32 j = 0; j < nw;) {
            u32 run = q - k;
            if (run > nw - j) run = nw - j;
            if (i == 0) copy_run(alive + j, pat + k, run);
            else and_run(alive + j, pat + k, run);
            j += run;
            k = 0;
        }
    }
    /* Clip to [lo_i, hi_i). */
    for (u32 j = 0; j < (lo_i >> 6); j++) alive[j] = 0;
    if (lo_i & 63) alive[lo_i >> 6] &= ~UINT64_C(0) << (lo_i & 63);
    if (hi_i & 63) alive[nw - 1] &= (UINT64_C(1) << (hi_i & 63)) - 1;

    u32 n = 0;
    for (u32 j = lo_i >> 6; j < nw; j++) {
        list[n] = j;
        n += alive[j] != 0;
    }

    /* Phase 2: remaining primes walk the list of non-zero words. */
    for (u32 i = E->nstamp; i < E->nsp && n; i++) {
        const u32 q = E->q[i];
        const u64 fm = E->fm[i];
        u32 off = base[i] + dl[i];
        if (off >= q) off -= q;
        const u64 *bad = E->pat + E->pat_off[i];
        u32 m = 0;
        for (u32 x = 0; x < n; x++) {
            u32 j = list[x];
            u32 r = fastmod_u32(off + (j << 6), fm, q);
            u32 wi = r >> 6, sh = r & 63;
            u64 win = (bad[wi] >> sh) | ((bad[wi + 1] << 1) << (63 - sh));
            u64 v = alive[j] & ~win;
            alive[j] = v;
            list[m] = j;
            m += v != 0;
        }
        n = m;
    }
    return n;
}

static void group_offsets(worker_t *w, const u32 *dig)
{
    const engine_t *E = &g_eng;
    u32 rows[MAX_LAT];
    u128 a = E->Dconst;
    u32 wraps = 0;
    for (int v = 0; v < E->nvar; v++) {
        u32 d = dig[v];
        a += E->Dvar[v][d];
        if (a >= E->M) {
            a -= E->M;
            wraps++;
        }
        rows[v] = E->var_row[v] + d;
    }
    w->a_prefix = a;
    /* cpref = d_const + sum of d_var rows - wraps (mod q), since
     * a_prefix = Dconst + sum D - wraps*M and M * M^-1 = 1 (mod q). */
    const u32 n = E->nsp;
    const u32 *restrict q = E->q;
    u32 *restrict acc = w->cpref;
    const u32 *restrict dc = E->d_const;
    for (u32 i = 0; i < n; i++) {
        u32 y = dc[i] + q[i] - wraps;           /* wraps < q: lattice has fewer primes than q */
        acc[i] = y >= q[i] ? y - q[i] : y;
    }
    for (int v = 0; v < E->nvar; v++) {
        const u32 *restrict row = E->d_var + (size_t)rows[v] * n;
        for (u32 i = 0; i < n; i++) {
            u32 y = acc[i] + row[i];
            acc[i] = y >= q[i] ? y - q[i] : y;
        }
    }
}

static void segment_offsets(worker_t *w, const range_t *R, u64 s)
{
    const engine_t *E = &g_eng;
    const u32 n = E->nsp;
    const u32 *q = E->q;
    if (w->have_qs && w->qs_range == R && w->qs_seg == s) return;
    if (s == 0) {
        memcpy(w->qs, R->qb_mod, sizeof(u32) * n);
    } else if (w->have_qs && w->qs_range == R && w->qs_seg + 1 == s) {
        for (u32 i = 0; i < n; i++) {
            u32 y = w->qs[i] + R->segq_mod[i];
            w->qs[i] = y >= q[i] ? y - q[i] : y;
        }
    } else {
        u64 off = s * R->segq;
        for (u32 i = 0; i < n; i++)
            w->qs[i] = (u32)((R->qb_mod[i] + off % q[i]) % q[i]);
    }
    w->have_qs = true;
    w->qs_range = R;
    w->qs_seg = s;
}

/* Makes group number g the worker's current group. */
static void set_group(worker_t *w, u64 g)
{
    if (w->have_group && w->group == g) return;
    u32 dig[MAX_LAT];
    group_digits(&g_eng, g, dig);
    group_offsets(w, dig);
    w->have_group = true;
    w->group = g;
}

/* Makes a group drawn at random the worker's current group (hunt). */
static void set_random_group(worker_t *w)
{
    u32 dig[MAX_LAT];
    random_digits(&g_eng, w->rng, dig);
    group_offsets(w, dig);
    w->have_group = false;                      /* it has no number */
}

/* Processes segment s of range R in the worker's current group: one work unit. */
static void process_unit(worker_t *w, const range_t *R, u64 s)
{
    const engine_t *E = &g_eng;
    segment_offsets(w, R, s);
    {
        const u32 n = E->nsp;
        const u32 *restrict q = E->q;
        const u32 *restrict cp = w->cpref, *restrict qs = w->qs;
        u32 *restrict c0 = w->c0, *restrict c1 = w->c1;
        for (u32 i = 0; i < n; i++) {
            u32 y = cp[i] + qs[i];
            y = y >= q[i] ? y - q[i] : y;
            c0[i] = y;
            c1[i] = (y ? y : q[i]) - 1;
        }
    }
    const u64 seg_start = s * R->segq;
    const u64 seg_end = seg_start + R->segq < R->nq ? seg_start + R->segq : R->nq;
    for (u32 k = 0; k < E->n_inner; k++) {
        u128 a = w->a_prefix + E->Dinner[k];
        bool wrap = a >= E->M;
        if (wrap) a -= E->M;
        /* Valid positions of this line: p >= lo needs Q >= 1 when a < rem;
         * p <= hi needs Q <= nq - 2 when a > hrem. */
        u64 qmin = a < R->rem ? 1 : 0;
        u64 qend = R->nq - (a > R->hrem ? 1 : 0);
        u64 from = qmin > seg_start ? qmin : seg_start;
        u64 to = qend < seg_end ? qend : seg_end;
        if (from >= to) continue;
        const u32 *base = wrap ? w->c1 : w->c0;
        const u32 *dl = E->d_inner + (size_t)k * E->nsp;
        u32 n = sieve_line(w, base, dl, (u32)(from - seg_start), (u32)(to - seg_start));
        w->qpoints += to - from;
        for (u32 x = 0; x < n; x++) {
            u32 j = w->list[x];
            u64 v = w->alive[j];
            while (v) {
                u32 b = (u32)__builtin_ctzll(v);
                v &= v - 1;
                test_candidate(w, R, a, seg_start + ((u64)j << 6) + b);
            }
        }
    }
}

/* --- sweep --- */

static void *sweep_worker(void *arg)
{
    worker_t *w = arg;
    const range_t *R = &g_ranges[0];
    while (!atomic_load(&g_stop)) {
        /* Publish a lower bound before claiming, so a checkpoint taken in
         * between never passes over this thread's batch. */
        atomic_store(&w->inflight, atomic_load(&g_next_unit));
        u64 start = atomic_fetch_add(&g_next_unit, g_batch);
        if (start >= g_total_units) break;
        atomic_store(&w->inflight, start);
        u64 end = start + g_batch < g_total_units ? start + g_batch : g_total_units;
        /* A claimed batch is finished also after a stop, so that the finished
         * units always form one prefix and every find in it can be written. */
        for (u64 u = start; u < end; u++) {
            set_group(w, u / R->nseg);
            w->unit = u;
            process_unit(w, R, u % R->nseg);
            w->units++;
            worker_publish(w);
            atomic_store(&w->inflight, u + 1);
        }
    }
    atomic_store(&w->inflight, UINT64_MAX);
    atomic_fetch_sub(&g_running, 1);
    return NULL;
}

/* Every unit below the returned index is finished. */
static u64 sweep_low_water(void)
{
    u64 lw = atomic_load(&g_next_unit);
    for (int i = 0; i < g_nworkers; i++) {
        u64 f = atomic_load(&g_workers[i].inflight);
        if (f < lw) lw = f;
    }
    return lw < g_total_units ? lw : g_total_units;
}

/* --- hunt --- */

static const range_t *pick_range(worker_t *w)
{
    if (g_nranges == 1) return &g_ranges[0];
    double x = rng_unit(w->rng);
    for (int i = 0; i < g_nranges - 1; i++)
        if (x < g_ranges[i].pick) return &g_ranges[i];
    return &g_ranges[g_nranges - 1];
}

static void *hunt_worker(void *arg)
{
    worker_t *w = arg;
    while (!atomic_load_explicit(&g_stop, memory_order_relaxed)) {
        const range_t *R = pick_range(w);
        set_random_group(w);
        process_unit(w, R, rng_below(w->rng, R->nseg));
        w->units++;
        worker_publish(w);
    }
    atomic_fetch_sub(&g_running, 1);
    return NULL;
}

/* ======================================================================
 * Checkpoints (sweep)
 * ====================================================================== */

/* Unsigned decimal digits: no sign, spaces or leading zeros ("0" is fine). */
static bool parse_u64_dec(const char *str, u64 *out)
{
    if (!*str || (str[0] == '0' && str[1])) return false;
    u64 v = 0;
    for (; *str; str++) {
        if (*str < '0' || *str > '9') return false;
        const u64 d = (u64)(*str - '0');
        if (v > (UINT64_MAX - d) / 10) return false;
        v = v * 10 + d;
    }
    *out = v;
    return true;
}

/* The directory part of path ("." when there is none). */
static char *dir_of(const char *path)
{
    const char *slash = strrchr(path, '/');
    if (!slash) return xsprintf(".");
    return slash == path ? xsprintf("/") : xsprintf("%.*s", (int)(slash - path), path);
}

/* The absolute path of p, also when p does not exist yet (its directory
 * must); NULL when the directory does not exist. */
static char *canonical_path(const char *p)
{
    char *r = realpath(p, NULL);
    if (r) return r;
    char *dir = dir_of(p);
    char *rd = realpath(dir, NULL);
    free(dir);
    if (!rd) return NULL;
    const char *slash = strrchr(p, '/');
    char *out = xsprintf("%s/%s", strcmp(rd, "/") ? rd : "", slash ? slash + 1 : p);
    free(rd);
    return out;
}

/* Syncs the directory that holds path, so that a new or renamed entry in it
 * is durable. File systems that cannot sync a directory (EINVAL) pass. */
static bool sync_dir_of(const char *path)
{
    char *dir = dir_of(path);
    const int fd = open(dir, O_RDONLY);
    bool ok = fd >= 0;
    if (ok) {
        ok = fsync(fd) == 0 || errno == EINVAL || errno == ENOTSUP;
        close(fd);
    }
    if (!ok) {
        const int e = errno;
        char *m = xsprintf("cannot sync the directory %s: %s; stopping. A file just created or renamed there "
                           "may not survive a power loss; the checkpoint and the output agree either way",
                           dir, strerror(e));
        io_stop(m);
        free(m);
    }
    free(dir);
    return ok;
}

/* The FNV-1a hash of the first n bytes of the open file fd. */
static u64 hash_prefix(int fd, u64 n, const char *name)
{
    static char buf[1 << 16];
    u64 h = FNV_INIT, at = 0;
    while (at < n) {
        const size_t want = n - at < sizeof buf ? (size_t)(n - at) : sizeof buf;
        const ssize_t got = pread(fd, buf, want, (off_t)at);
        if (got <= 0) die("cannot read %s: %s", name, got < 0 ? strerror(errno) : "it is shorter than expected");
        h = fnv1a(h, buf, (size_t)got);
        at += (u64)got;
    }
    return h;
}

static char *checkpoint_params(void)
{
    const range_t *R = &g_ranges[0];
    char *lo = mpz_get_str(NULL, 16, R->lo), *hi = mpz_get_str(NULL, 16, R->hi);
    size_t n = strlen(lo) + strlen(hi) + 256;
    char *s = xmalloc(n);
    snprintf(s, n, "kind=%d lo=0x%s hi=0x%s depth=%d log=%d lattice=%u segq=%" PRIu64
             " nseg=%" PRIu64 " groups=%" PRIu64 " units=%" PRIu64,
             g_eng.kind, lo, hi, g_eng.depth, C.log_min, g_eng.lat_max, R->segq, R->nseg,
             g_eng.ngroups, g_total_units);
    free(lo);
    free(hi);
    return s;
}

/* Writes the checkpoint to a new temporary file in its directory and renames
 * it into place. Its last line is a hash of all the others. Returns false
 * (after a message) when that fails. */
static bool write_checkpoint(u64 next_unit, u64 out_bytes, u64 out_hash)
{
    char *params = checkpoint_params();
    char *body = xsprintf("%s\nparams %s\nnext_unit %" PRIu64 "\ntotal_units %" PRIu64 "\noutput %s\noutput_bytes %"
                          PRIu64 "\noutput_hash %016" PRIx64 "\n",
                          CKPT_MAGIC, params, next_unit, g_total_units, g_out_path, out_bytes, out_hash);
    free(params);
    char *tmp = xsprintf("%s.XXXXXX", C.checkpoint);
    const int fd = mkstemp(tmp);
    FILE *f = fd >= 0 ? fdopen(fd, "w") : NULL;
    if (!f) {
        io_fail("cannot create a temporary checkpoint", tmp);
        if (fd >= 0) {
            close(fd);
            unlink(tmp);
        }
        free(tmp);
        free(body);
        return false;
    }
    fprintf(f, "%scheck %016" PRIx64 "\n", body, fnv1a(FNV_INIT, body, strlen(body)));
    free(body);
    bool ok = !ferror(f) && fflush(f) == 0 && fsync(fd) == 0;
    ok = fclose(f) == 0 && ok;
    if (ok) ok = rename(tmp, C.checkpoint) == 0;
    if (ok) {
        ok = sync_dir_of(C.checkpoint);
    } else {
        io_fail("cannot write checkpoint", C.checkpoint);
        unlink(tmp);
    }
    free(tmp);
    return ok;
}

/* Makes the finds of all units below lw durable (commit_finds(lw) has written
 * them), then records lw, the size of the output and its hash. */
static bool save_progress(u64 lw)
{
    pthread_mutex_lock(&g_out_lock);
    bool ok = out_sync();
    struct stat st;
    if (ok && (fstat(fileno(g_out), &st) != 0 || (u64)st.st_size != g_out_size)) {
        io_fail_text("the output file was changed by another program");
        ok = false;
    }
    const u64 bytes = g_out_size, hash = g_out_hash;
    pthread_mutex_unlock(&g_out_lock);
    return ok && write_checkpoint(lw, bytes, hash);
}

/* The monitor's sweep work at every tick: writes the finds of finished units
 * and saves a checkpoint when one is due. */
static void sweep_tick(double t, double *last_ckpt)
{
    const u64 lw = sweep_low_water();
    commit_finds(lw);
    if (C.checkpoint && !atomic_load(&g_io_failed) && t - *last_ckpt >= C.ckpt_interval) {
        save_progress(lw);
        *last_ckpt = t;
    }
}

typedef struct {
    u64 next, total, out_bytes, out_hash;
    char *out_path;
} ckpt_t;

/* Exactly 16 lower-case hex digits. */
static bool parse_hex64(const char *str, u64 *out)
{
    u64 v = 0;
    int n = 0;
    for (; *str; str++, n++) {
        const char c = *str;
        if (n == 16 || !((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'))) return false;
        v = v << 4 | (u64)(c <= '9' ? c - '0' : c - 'a' + 10);
    }
    if (n != 16) return false;
    *out = v;
    return true;
}

/* Reads the checkpoint strictly: the first line names this program and
 * format, the last line is the hash of all lines before it, and each field
 * appears exactly once with a plain value. */
static void read_checkpoint(ckpt_t *ck)
{
    FILE *f = fopen(C.checkpoint, "r");
    if (!f) die("--resume: cannot open checkpoint %s: %s", C.checkpoint, strerror(errno));
    static char buf[1 << 16];
    const size_t n = fread(buf, 1, sizeof buf - 1, f);
    const bool rerr = ferror(f) || !feof(f);
    fclose(f);
    if (rerr) die("--resume: cannot read %s, or it is too large", C.checkpoint);
    buf[n] = 0;
    const size_t mlen = strlen(CKPT_MAGIC);
    if (strncmp(buf, CKPT_MAGIC, mlen) || buf[mlen] != '\n')
        die("--resume: %s is not a checkpoint of this program and format (it starts with \"%.*s\")", C.checkpoint,
            (int)strcspn(buf, "\n") < 60 ? (int)strcspn(buf, "\n") : 60, buf);
    if (memchr(buf, 0, n) || buf[n - 1] != '\n') die("--resume: %s is damaged: it is cut off", C.checkpoint);
    buf[n - 1] = 0;
    char *nl = strrchr(buf, '\n');          /* ends the line before the last */
    u64 want = 0;
    if (!nl || strncmp(nl + 1, "check ", 6) || !parse_hex64(nl + 7, &want)
        || fnv1a(FNV_INIT, buf, (size_t)(nl + 1 - buf)) != want)
        die("--resume: %s is damaged: its check line does not match the other lines", C.checkpoint);
    nl[1] = 0;
    char *params = checkpoint_params();
    int seen[6] = {0, 0, 0, 0, 0, 0}, nline = 1;
    memset(ck, 0, sizeof *ck);
    for (char *line = buf + mlen + 1, *eol; *line; line = eol + 1) {
        eol = strchr(line, '\n');
        *eol = 0;
        nline++;
        if (!strncmp(line, "params ", 7)) {
            seen[0]++;
            if (strcmp(line + 7, params))
                die("--resume: checkpoint %s was written for different parameters\n  expected: %s",
                    C.checkpoint, params);
            continue;
        }
        if (!strncmp(line, "output ", 7)) {
            seen[1]++;
            free(ck->out_path);
            ck->out_path = xsprintf("%s", line + 7);
            continue;
        }
        u64 *field = NULL;
        const char *val = NULL;
        int idx = 0;
        bool hex = false;
        if (!strncmp(line, "next_unit ", 10)) {
            idx = 2, val = line + 10, field = &ck->next;
        } else if (!strncmp(line, "total_units ", 12)) {
            idx = 3, val = line + 12, field = &ck->total;
        } else if (!strncmp(line, "output_bytes ", 13)) {
            idx = 4, val = line + 13, field = &ck->out_bytes;
        } else if (!strncmp(line, "output_hash ", 12)) {
            idx = 5, val = line + 12, field = &ck->out_hash, hex = true;
        } else {
            die("--resume: %s: unexpected line %d: %.60s", C.checkpoint, nline, line);
        }
        seen[idx]++;
        if (!(hex ? parse_hex64(val, field) : parse_u64_dec(val, field)))
            die("--resume: %s: bad value on line %d: %.60s", C.checkpoint, nline, line);
    }
    for (int i = 0; i < 6; i++)
        if (seen[i] != 1) die("--resume: %s is damaged: a field is missing or repeated", C.checkpoint);
    if (ck->total != g_total_units)
        die("--resume: checkpoint %s was written for different parameters\n  expected: %s", C.checkpoint, params);
    if (ck->next > ck->total)
        die("--resume: %s is damaged: next_unit %" PRIu64 " is past the last unit (%" PRIu64 ")", C.checkpoint,
            ck->next, ck->total);
    free(params);
}

/* True for a find record of kind letter kc, "CC<len><kc> 0x<hex>\n". */
static bool is_record(const char *str, char kc)
{
    if (strncmp(str, "CC", 2) || str[2] < '1' || str[2] > '9') return false;
    str += 2;
    while (*str >= '0' && *str <= '9') str++;
    if (*str != kc || strncmp(str + 1, " 0x", 3)) return false;
    str += 4;
    if (!isxdigit((unsigned char)*str)) return false;
    while (isxdigit((unsigned char)*str)) str++;
    return !strcmp(str, "\n");
}

/* Resuming into the output the checkpoint was written with (open as fd, size
 * bytes): the part the checkpoint vouches for must be unchanged, and what the
 * stopped run wrote after it (finds of units that run again) is moved to a
 * side file, so that every find is in the output exactly once. Anything else
 * stops the resume and leaves both files as they are. */
static void reconcile_output(const ckpt_t *ck, int fd, u64 size)
{
    if (strcmp(ck->out_path, g_out_path)) die("--resume: the checkpoint belongs to output %s", ck->out_path);
    if (size < ck->out_bytes)
        die("--resume: output %s has %" PRIu64 " bytes, fewer than the %" PRIu64 " the checkpoint recorded",
            C.output, size, ck->out_bytes);
    if (hash_prefix(fd, ck->out_bytes, C.output) != ck->out_hash)
        die("--resume: the first %" PRIu64 " bytes of %s do not match the checkpoint (changed or damaged); "
            "nothing was changed", ck->out_bytes, C.output);
    g_out_size = ck->out_bytes;
    g_out_hash = ck->out_hash;
    if (size == ck->out_bytes) return;
    const size_t tn = (size_t)(size - ck->out_bytes);
    char *tail = xmalloc(tn + 1);
    for (size_t at = 0; at < tn;) {
        const ssize_t got = pread(fd, tail + at, tn - at, (off_t)(ck->out_bytes + at));
        if (got <= 0) die("--resume: cannot read %s", C.output);
        at += (size_t)got;
    }
    tail[tn] = 0;
    const char kc = g_eng.kind == 1 ? 'a' : 'b';
    const char *done = "# " V40_NAME " done: sweep";
    char line[8192];
    for (size_t at = 0; at < tn;) {
        const char *nl = (const char *)memchr(tail + at, '\n', tn - at);
        if (!nl) break;                     /* a last line cut off by the stop */
        const size_t len = (size_t)(nl - (tail + at)) + 1;
        if (len >= sizeof line || memchr(tail + at, 0, len))
            die("--resume: %s has an unreadable line after the checkpoint; nothing was changed", C.output);
        memcpy(line, tail + at, len);
        line[len] = 0;
        if (!is_record(line, kc) && strncmp(line, g_head, strlen(g_head)) && strncmp(line, done, strlen(done)))
            die("--resume: %s has a line after the checkpoint that this sweep did not write:\n  %s"
                "nothing was changed; resume with another --output file", C.output, line);
        at += len;
    }
    char *side = xsprintf("%s.after-checkpoint-%ld", C.output, (long)time(NULL));
    const int sfd = open(side, O_WRONLY | O_CREAT | O_EXCL, 0644);
    bool ok = sfd >= 0;
    for (size_t at = 0; ok && at < tn;) {
        const ssize_t put = write(sfd, tail + at, tn - at);
        ok = put > 0;
        at += ok ? (size_t)put : 0;
    }
    ok = ok && fsync(sfd) == 0;
    if (sfd >= 0) ok = close(sfd) == 0 && ok;
    if (!ok) die("--resume: cannot save the end of %s to %s: %s; nothing was changed", C.output, side, strerror(errno));
    if (!sync_dir_of(side) || ftruncate(fd, (off_t)ck->out_bytes) != 0 || fsync(fd) != 0)
        die("--resume: cannot shorten %s: %s", C.output, strerror(errno));
    if (!C.quiet)
        printf("Resume: moved the last %zu bytes of %s, written after the checkpoint, to %s\n", tn, C.output, side);
    free(side);
    free(tail);
}

/* Opens the output. A checkpointed sweep needs a regular file under its own
 * name (not a symbolic link): it is locked for the run, must not be the
 * checkpoint, and a resume reconciles it with the checkpoint first. */
static void open_output(const ckpt_t *ck)
{
    if (!C.checkpoint) {
        g_out = fopen(C.output, "a");
        if (!g_out) die("cannot open %s: %s", C.output, strerror(errno));
        struct stat st;
        g_out_regular = fstat(fileno(g_out), &st) == 0 && S_ISREG(st.st_mode);
        g_out_size = g_out_regular ? (u64)st.st_size : 0;
        return;
    }
    struct stat lst, st, sc;
    if (C.resume) {
        /* Only the output the checkpoint vouches for; checked before it is opened. */
        char *cp = canonical_path(C.output);
        if (!cp || strcmp(cp, ck->out_path))
            die("--resume: the checkpoint belongs to output %s; resume with that file (-o), "
                "or start the sweep again", ck->out_path);
        free(cp);
    }
    const bool existed = lstat(C.output, &lst) == 0;
    const int fd = open(C.output, O_RDWR | O_CREAT | O_APPEND | O_NOFOLLOW, 0644);
    if (fd < 0)
        die("cannot open %s: %s%s", C.output, strerror(errno),
            errno == ELOOP ? " (a checkpointed sweep needs the file's own name, not a link)" : "");
    if (fstat(fd, &st) != 0 || !S_ISREG(st.st_mode))
        die("--output %s: a checkpointed sweep needs a regular file", C.output);
    if (flock(fd, LOCK_EX | LOCK_NB) != 0) die("--output %s is in use by another run", C.output);
    g_out_path = canonical_path(C.output);
    char *pc = canonical_path(C.checkpoint);
    const bool same = (pc && g_out_path && !strcmp(pc, g_out_path))
                      || (stat(C.checkpoint, &sc) == 0 && sc.st_dev == st.st_dev && sc.st_ino == st.st_ino);
    free(pc);
    if (same) die("--output and --checkpoint name the same file");
    if (!g_out_path || strchr(g_out_path, '\n')) die("--output %s: cannot use this file name", C.output);
    if (!existed && !sync_dir_of(C.output)) exit(3);
    g_out_regular = true;
    if (C.resume) {
        reconcile_output(ck, fd, (u64)st.st_size);
    } else {
        g_out_size = (u64)st.st_size;
        g_out_hash = hash_prefix(fd, g_out_size, C.output);
    }
    g_out = fdopen(fd, "a");
    if (!g_out) die("cannot open %s: %s", C.output, strerror(errno));
}

/* ======================================================================
 * Run: monitor, status, summary
 * ====================================================================== */

static void on_signal(int sig)
{
    (void)sig;
    g_signal = 1;
}

static void totals(u64 *units, u64 *qpoints, u64 *surv, u64 *prps)
{
    *units = *qpoints = *surv = *prps = 0;
    for (int i = 0; i < g_nworkers; i++) {
        *units += atomic_load_explicit(&g_workers[i].pub_units, memory_order_relaxed);
        *qpoints += atomic_load_explicit(&g_workers[i].pub_qpoints, memory_order_relaxed);
        *surv += atomic_load_explicit(&g_workers[i].pub_survivors, memory_order_relaxed);
        *prps += atomic_load_explicit(&g_workers[i].pub_prps, memory_order_relaxed);
    }
}

/* log2 of the integers that one Q position stands for (M / lines). */
static double ints_per_qpoint_log2(void)
{
    return u128_log2(g_eng.M) - g_eng.lgroups - log2((double)g_eng.n_inner);
}

static void format_eta(char *buf, size_t n, double sec)
{
    if (!(sec > 0) || sec > 1e12) snprintf(buf, n, "-");
    else if (sec < 3600) snprintf(buf, n, "%.0fm", sec / 60);
    else if (sec < 86400) snprintf(buf, n, "%.1fh", sec / 3600);
    else snprintf(buf, n, "%.1fd", sec / 86400);
}

static void print_status(double elapsed)
{
    u64 units, qp, surv, prps;
    totals(&units, &qp, &surv, &prps);
    double e = elapsed > 0 ? elapsed : 1e-9;
    double qrate = (double)qp / e;
    double irate = qrate > 0 ? log2(qrate) + ints_per_qpoint_log2() : 0;
    pthread_mutex_lock(&g_out_lock);
    u64 found = g_found_total;
    int best = g_best_len;
    pthread_mutex_unlock(&g_out_lock);
    if (C.sequential) {
        double done = (double)(g_resume_from + units);
        double pct = 100.0 * done / (double)g_total_units;
        char eta[32];
        format_eta(eta, sizeof eta, units ? e / (double)units * (double)(g_total_units - g_resume_from - units) : 0);
        printf("[v40] %.4f%% | units %" PRIu64 "/%" PRIu64 " | %.3g Q/s (2^%.2f int/s) | surv %" PRIu64
               " | prp %" PRIu64 " | finds %" PRIu64 " | best CC%d | %.0fs | ETA %s\n",
               pct, g_resume_from + units, g_total_units, qrate, irate, surv, prps, found, best, elapsed, eta);
    } else {
        printf("[v40 hunt] units %" PRIu64 " | %.3g Q/s (2^%.2f int/s) | surv %" PRIu64 " | prp %" PRIu64
               " | finds %" PRIu64 " | best CC%d | %.0fs\n",
               units, qrate, irate, surv, prps, found, best, elapsed);
    }
    fflush(stdout);
}

static void print_summary(double elapsed, bool complete)
{
    u64 units, qp, surv, prps;
    totals(&units, &qp, &surv, &prps);
    char kc = g_eng.kind == 1 ? 'a' : 'b';
    double e = elapsed > 0 ? elapsed : 1e-9;
    printf("\n=== SUMMARY ===\n");
    printf("Mode: %s | kind %d | target CC%d | depth %d | log >= %d | sieve %u | lattice %u#\n",
           C.sequential ? "sweep" : "hunt", g_eng.kind, C.target, g_eng.depth, C.log_min,
           g_eng.sieve_limit, g_eng.lat_max);
    if (C.sequential)
        printf("Units: %" PRIu64 " of %" PRIu64 " this run (resumed at %" PRIu64 ")\n",
               units, g_total_units, g_resume_from);
    else
        printf("Units: %" PRIu64 "\n", units);
    printf("Positions: %" PRIu64 " | survivors: %" PRIu64 " | base-2 PRP: %" PRIu64 "\n", qp, surv, prps);
    printf("Rate: %.4g positions/s (2^%.2f integers/s)\n", (double)qp / e,
           qp ? log2((double)qp / e) + ints_per_qpoint_log2() : 0.0);
    printf("Chains reported: %" PRIu64 "\n", g_found_total);
    for (int i = 1; i <= 2 * MAX_CHAIN; i++)
        if (g_found_by_len[i])
            printf("  CC%2d%c: %" PRIu64 "%s\n", i, kc, g_found_by_len[i], i >= C.target ? " *** TARGET" : "");
    if (g_out) printf("Records written to %s: %" PRIu64 "\n", C.output, g_saved);
    printf("Time: %.3f s\n", elapsed);
    fflush(stdout);
    if (g_out) {
        char *foot = xsprintf("# %s done: %s units=%" PRIu64 " found=%" PRIu64 " time=%.1fs%s\n", V40_NAME,
                              C.sequential ? "sweep" : "hunt", units, g_found_total, elapsed,
                              C.sieve_only ? " sieve-only" : complete ? " complete" : "");
        pthread_mutex_lock(&g_out_lock);
        out_puts(foot);
        out_flush();
        pthread_mutex_unlock(&g_out_lock);
        free(foot);
    }
}

/* Ends a run: writes the finds of the finished units, the summary and the
 * footer, closes the output and then saves the checkpoint. Returns false when
 * an output or checkpoint write failed; the success marker is withheld then. */
static bool finish_run(double elapsed, bool complete)
{
    u64 lw = 0;
    if (C.sequential) {
        lw = sweep_low_water();
        /* With a checkpoint, finds of units from lw on are found again on
         * resume; without one nothing runs again, so all are written. */
        commit_finds(C.checkpoint ? lw : UINT64_MAX);
        drop_pending();
    }
    if (atomic_load(&g_io_failed)) complete = false;
    print_summary(elapsed, complete);
    bool ok = !atomic_load(&g_io_failed);
    u64 bytes = 0, hash = 0;
    if (ok && g_out) {
        pthread_mutex_lock(&g_out_lock);
        ok = out_sync();
        struct stat st;
        if (ok && C.checkpoint && (fstat(fileno(g_out), &st) != 0 || (u64)st.st_size != g_out_size)) {
            io_fail_text("the output file was changed by another program");
            ok = false;
        }
        bytes = g_out_size;
        hash = g_out_hash;
        pthread_mutex_unlock(&g_out_lock);
    }
    if (g_out) {
        if (fclose(g_out) != 0) io_fail("cannot close", C.output);
        g_out = NULL;
    }
    ok = ok && !atomic_load(&g_io_failed);
    if (ok && C.checkpoint) ok = write_checkpoint(lw, bytes, hash);
    if (ok && complete)
        printf("%s\n", C.sieve_only ? "SIEVE-ONLY RUN COMPLETE (no candidate was tested)" : "SEARCH COMPLETE");
    if (!ok) printf("NOT COMPLETE: a write failed (see the error above); the checkpoint keeps the last safe state\n");
    fflush(stdout);
    return ok;
}

/* Starts the workers and monitors them until they finish or are stopped.
 * Returns true when a sweep finished every unit. */
static bool run_workers(void)
{
    atomic_store(&g_stop, false);
    g_signal = 0;
    atomic_store(&g_running, g_nworkers);
    for (int i = 0; i < g_nworkers; i++) {
        if (pthread_create(&g_workers[i].thread, NULL, C.sequential ? sweep_worker : hunt_worker,
                           &g_workers[i]) != 0)
            die("cannot start thread %d", i);
    }
    double t0 = now_sec(), last_report = t0, last_ckpt = t0;
    while (atomic_load(&g_running) > 0) {
        sleep_sec(0.05);
        double t = now_sec();
        if (g_signal && !atomic_load(&g_stop)) {
            atomic_store(&g_stop, true);
            if (!g_collect) fprintf(stderr, "\nstopping (signal); finishing current units...\n");
        }
        if (C.time_limit > 0 && t - t0 >= C.time_limit) atomic_store(&g_stop, true);
        if (!C.quiet && !g_collect && C.report > 0 && t - last_report >= C.report) {
            print_status(t - t0);
            last_report = t;
        }
        if (C.sequential) sweep_tick(t, &last_ckpt);
    }
    for (int i = 0; i < g_nworkers; i++) pthread_join(g_workers[i].thread, NULL);
    return C.sequential && sweep_low_water() >= g_total_units;
}

/* Builds engine, ranges and workers for the current configuration. */
static void setup_search(void)
{
    /* Ranges. */
    int nb = C.sequential || C.prefix ? 1 : C.bits_max - C.bits_min + 1;
    mpz_t lo[BITS_MAX + 1], hi[BITS_MAX + 1];
    int bits_of[BITS_MAX + 1];
    mpz_t span, span_min, span_max;
    mpz_inits(span, span_min, span_max, NULL);
    for (int i = 0; i < nb; i++) {
        mpz_inits(lo[i], hi[i], NULL);
        int bits = nb == 1 ? C.bits : C.bits_min + i, pb;
        const char *err = band_bounds(bits, nb == 1 ? C.prefix : NULL, lo[i], hi[i], &pb);
        if (err) die("%s", err);
        bits_of[i] = bits;
        mpz_sub(span, hi[i], lo[i]);
        mpz_add_ui(span, span, 1);
        if (i == 0 || mpz_cmp(span, span_min) < 0) mpz_set(span_min, span);
        if (i == 0 || mpz_cmp(span, span_max) > 0) mpz_set(span_max, span);
    }
    u32 P = choose_lattice(span_min, span_max, C.lattice_cap, C.min_line_bits, C.kind, C.depth,
                           C.seg_words, C.sequential);
    if (!P) {
        if (C.sequential) die("range too large to sweep (more than 2^62 units): narrow it with --prefix");
        die("range too large (more than 2^62 positions per line even at %u#): narrow it with --prefix",
            C.lattice_cap);
    }
    engine_init(&g_eng, C.kind, C.depth, P, C.sieve_limit, C.stamp_limit);

    g_nranges = nb;
    g_ranges = xcalloc((size_t)nb, sizeof(range_t));
    double wsum = 0;
    for (int i = 0; i < nb; i++) {
        const char *err = range_init(&g_ranges[i], &g_eng, bits_of[i], lo[i], hi[i], C.seg_words);
        if (err) die("%s", err);
        mpz_sub(span, hi[i], lo[i]);
        mpz_add_ui(span, span, 1);
        g_ranges[i].pick = C.uniform_bands ? 1.0 : mpz_get_d(span);
        wsum += g_ranges[i].pick;
        mpz_clears(lo[i], hi[i], NULL);
    }
    double acc = 0;
    for (int i = 0; i < nb; i++) {
        acc += g_ranges[i].pick / wsum;
        g_ranges[i].pick = acc;
    }
    mpz_clears(span, span_min, span_max, NULL);

    g_nworkers = C.threads;
    g_workers = xcalloc((size_t)g_nworkers, sizeof(worker_t));
    for (int i = 0; i < g_nworkers; i++) worker_init(&g_workers[i], i);

    memset(g_found_by_len, 0, sizeof g_found_by_len);
    g_found_total = 0;
    g_best_len = 0;
    if (C.sequential) {
        const range_t *R = &g_ranges[0];
        if (R->nunits == 0) die("range too large to sweep: narrow it with --prefix");
        g_total_units = R->nunits;
        g_resume_from = 0;                      /* main() moves it when resuming */
        atomic_store(&g_next_unit, 0);
        /* Batches of about 2^22 positions; at least 64 batches per thread. */
        u64 per_unit = (u64)g_eng.n_inner * R->segq;
        u64 b = per_unit ? ((UINT64_C(1) << 22) + per_unit - 1) / per_unit : 1;
        u64 cap = g_total_units / ((u64)g_nworkers * 64);
        if (b > cap) b = cap;
        g_batch = b ? b : 1;
    }
}

static void teardown_search(void)
{
    for (int i = 0; i < g_nworkers; i++) worker_free(&g_workers[i]);
    free(g_workers);
    g_workers = NULL;
    g_nworkers = 0;
    for (int i = 0; i < g_nranges; i++) range_free(&g_ranges[i]);
    free(g_ranges);
    g_ranges = NULL;
    g_nranges = 0;
    engine_free(&g_eng);
}

static void print_setup(void)
{
    const engine_t *E = &g_eng;
    char kc = E->kind == 1 ? 'a' : 'b';
    printf("%s %s | Cunningham chains of the %s kind (CC..%c)\n", V40_NAME, V40_VERSION,
           E->kind == 1 ? "first" : "second", kc);
    printf("Target CC%d | sieve depth %d | report >= %d | sieve limit %u (stamp <= %u: %u primes, list: %u primes)\n",
           C.target, E->depth, C.log_min, E->sieve_limit, E->stamp_limit, E->nstamp, E->nsp - E->nstamp);
    char groups[32];
    if (E->ngroups) snprintf(groups, sizeof groups, "%" PRIu64, E->ngroups);
    else snprintf(groups, sizeof groups, "2^%.2f", E->lgroups);
    printf("Lattice %u# (2^%.2f) | lines %s x %u = 2^%.2f | one position = 2^%.2f integers\n",
           E->lat_max, u128_log2(E->M), groups, E->n_inner,
           E->lgroups + log2((double)E->n_inner), ints_per_qpoint_log2());
    for (int i = 0; i < g_nranges; i++) {
        const range_t *R = &g_ranges[i];
        char *lo = mpz_get_str(NULL, 16, R->lo), *hi = mpz_get_str(NULL, 16, R->hi);
        char units[32];
        if (R->nunits) snprintf(units, sizeof units, "%" PRIu64, R->nunits);
        else snprintf(units, sizeof units, "2^%.2f", E->lgroups + log2((double)R->nseg));
        printf("Range %d bits: 0x%s .. 0x%s | %" PRIu64 " positions/line | %" PRIu64 " segment(s) of %" PRIu64
               " | %s units%s\n", R->bits, lo, hi, R->nq, R->nseg, R->segq, units,
               R->narrow ? "" : " | wide (GMP)");
        free(lo);
        free(hi);
    }
    printf("Mode: %s | threads %d\n", C.sequential ? "sweep (--sequential)" : "hunt (random units)", C.threads);
    if (!C.sequential) printf("Seed: %" PRIu64 " (--seed %" PRIu64 " repeats this hunt)\n", C.seed, C.seed);
    if (C.sieve_only) printf("SIEVE-ONLY BENCHMARK: no candidate is tested and no chain is reported\n");
    if (!C.sequential) {
        bool small = false;
        for (int i = 0; i < g_nranges; i++)
            small |= g_ranges[i].nunits && g_ranges[i].nunits < (UINT64_C(1) << 32);
        if (small)
            printf("Note: a hunt draws units at random, so in a range of fewer than 2^32 units it visits\n"
                   "units again and reports the same chains again; --sequential covers each unit once.\n");
    }
    printf("\n");
    fflush(stdout);
}

/* ======================================================================
 * Self-tests (--test)
 * ====================================================================== */

static int g_fail;

#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            g_fail++;                                       \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                   \
            fprintf(stderr, "\n");                          \
        }                                                   \
    } while (0)

static void test_prp(void)
{
    scratch_t sc;
    scratch_init(&sc);
    mpz_t n;
    mpz_init(n);
    /* All odd n below 2^18: Montgomery and GMP strong tests agree, and
     * every prime passes. */
    for (u64 x = 5; x < (1u << 18); x += 2) {
        mpz_set_ui(n, x);
        bool a = prp2_u128(x), b = prp2_gmp(n, &sc);
        CHECK(a == b, "prp2 mismatch at %" PRIu64, x);
        if (mpz_probab_prime_p(n, 25)) CHECK(a, "prime %" PRIu64 " failed the base-2 test", x);
    }
    /* Known base-2 strong pseudoprimes pass; GMP calls them composite. */
    const char *spsp[] = {"2047", "3277", "4033", "4681", "8321", "3825123056546413051", NULL};
    for (int i = 0; spsp[i]; i++) {
        mpz_set_str(n, spsp[i], 10);
        CHECK(prp2_u128(mpz_get_u128(n)), "spsp %s should pass base 2", spsp[i]);
        CHECK(!mpz_probab_prime_p(n, 25), "spsp %s should be composite", spsp[i]);
    }
    /* Random odd numbers and random primes up to 127 bits. */
    gmp_randstate_t rs;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, 40);
    for (int bits = 20; bits <= 127; bits++) {
        for (int i = 0; i < 300; i++) {
            mpz_urandomb(n, rs, (mp_bitcnt_t)bits);
            mpz_setbit(n, (mp_bitcnt_t)(bits - 1));
            mpz_setbit(n, 0);
            bool a = prp2_u128(mpz_get_u128(n)), b = prp2_gmp(n, &sc);
            CHECK(a == b, "prp2 mismatch at %d bits", bits);
        }
        for (int i = 0; i < 20; i++) {
            mpz_urandomb(n, rs, (mp_bitcnt_t)(bits - 1));
            mpz_setbit(n, (mp_bitcnt_t)(bits - 2));
            mpz_nextprime(n, n);
            if (mpz_sizeinbase(n, 2) > 127) continue;
            CHECK(prp2_u128(mpz_get_u128(n)), "random prime of %d bits failed", bits);
        }
    }
    /* 2^127 - 1 is prime; (2^61-1)(2^62+...) style composites fail. */
    mpz_set_ui(n, 0);
    mpz_setbit(n, 127);
    mpz_sub_ui(n, n, 1);
    CHECK(prp2_u128(mpz_get_u128(n)), "2^127-1 should pass");
    mpz_set_str(n, "170141183460469231731687303715884105703", 10);   /* 2^127 - 25: composite */
    CHECK(prp2_u128(mpz_get_u128(n)) == (mpz_probab_prime_p(n, 25) > 0), "2^127-25");
    gmp_randclear(rs);
    mpz_clear(n);
    scratch_clear(&sc);
}

static void test_forbidden(void)
{
    u8 forb[1024];
    for (u32 i = 0; i < g_nprimes && g_primes[i] < 1000; i++) {
        u32 q = g_primes[i];
        for (int kind = 1; kind <= 2; kind++) {
            for (int depth = 1; depth <= 24; depth++) {
                u32 n = forbidden_residues(q, kind, depth, forb);
                u32 cnt = 0;
                for (u32 x = 0; x < q; x++) {
                    /* Brute force: does q divide one of the first depth terms? */
                    u32 t = x;
                    bool hit = false;
                    for (int j = 0; j < depth; j++) {
                        if (t % q == 0) hit = true;
                        t = kind == 1 ? (2 * t + 1) % q : (2 * t + q - 1) % q;
                    }
                    if (q == 2) hit = (x == 0);
                    CHECK(hit == (forb[x] != 0), "forbidden q=%u kind=%d depth=%d x=%u", q, kind, depth, x);
                    cnt += hit;
                }
                CHECK(cnt == n, "forbidden count q=%u kind=%d depth=%d", q, kind, depth);
            }
        }
    }
}

/* Compares the sieve with a direct residue check, unit by unit. */
static void test_sieve_config(int kind, int depth, int bits, const char *prefix, u32 sieve_limit,
                              u32 stamp_limit, u32 seg_words, u32 lat_cap, int units_to_check)
{
    config_t saved = C;
    C.kind = kind;
    C.depth = depth;
    C.target = depth;
    C.log_min = depth;
    C.bits = bits;
    C.prefix = prefix;
    C.sequential = true;
    C.sieve_limit = sieve_limit;
    C.stamp_limit = stamp_limit;
    C.seg_words = seg_words;
    C.lattice_cap = lat_cap;
    C.threads = 1;
    C.sieve_only = true;
    setup_search();
    const engine_t *E = &g_eng;
    const range_t *R = &g_ranges[0];
    worker_t *w = &g_workers[0];

    /* Lattice: every line start has allowed residues. */
    u64 rs[4] = {1, 2, 3, (u64)depth * 977 + (u64)bits};
    for (int t = 0; t < 200; t++) {
        u32 dig[MAX_LAT];
        random_digits(E, rs, dig);
        u32 k = (u32)rng_below(rs, E->n_inner);
        u128 a = engine_line(E, dig, k);
        CHECK(a < E->M, "line start out of range");
        for (int j = 0; j < E->nlat; j++) {
            u32 r = mod_u128(a, E->lat_p[j]);
            bool ok = false;
            for (u32 c = 0; c < E->lat_cnt[j]; c++) ok |= E->lat_res[j][c] == r;
            CHECK(ok, "line residue %u mod %u not allowed", r, E->lat_p[j]);
        }
    }

    /* Forbidden residues of p for the direct check. */
    u8 **forb = xmalloc(sizeof(u8 *) * E->nsp);
    for (u32 i = 0; i < E->nsp; i++) {
        forb[i] = xmalloc(E->q[i]);
        forbidden_residues(E->q[i], kind, depth, forb[i]);
    }
    mpz_t p;
    mpz_init(p);
    u64 checked = 0, alive_total = 0;
    for (int t = 0; t < units_to_check; t++) {
        u64 u = (t == 0) ? 0 : (t == 1) ? R->nunits - 1 : rng_below(rs, R->nunits);
        u64 g = u / R->nseg, s = u % R->nseg;
        u32 dig[MAX_LAT];
        group_digits(E, g, dig);
        /* Run the real unit pipeline up to the sieve, line by line. */
        w->have_group = false;
        set_group(w, g);
        w->have_qs = false;
        segment_offsets(w, R, s);
        for (u32 i = 0; i < E->nsp; i++) {
            u32 y = w->cpref[i] + w->qs[i];
            y = y >= E->q[i] ? y - E->q[i] : y;
            w->c0[i] = y;
            w->c1[i] = (y ? y : E->q[i]) - 1;
        }
        u64 seg_start = s * R->segq;
        u64 seg_end = seg_start + R->segq < R->nq ? seg_start + R->segq : R->nq;
        for (u32 k = 0; k < E->n_inner; k++) {
            u128 a = w->a_prefix + E->Dinner[k];
            bool wrap = a >= E->M;
            if (wrap) a -= E->M;
            CHECK(a == engine_line(E, dig, k), "line start mismatch");
            u64 qmin = a < R->rem ? 1 : 0, qend = R->nq - (a > R->hrem ? 1 : 0);
            u64 from = qmin > seg_start ? qmin : seg_start, to = qend < seg_end ? qend : seg_end;
            if (from >= to) continue;
            u32 n = sieve_line(w, wrap ? w->c1 : w->c0, E->d_inner + (size_t)k * E->nsp,
                               (u32)(from - seg_start), (u32)(to - seg_start));
            /* Mark the listed words; words outside the list must be zero. */
            u8 *listed = xcalloc(C.seg_words, 1);
            for (u32 x = 0; x < n; x++) listed[w->list[x]] = 1;
            u32 *res = xmalloc(sizeof(u32) * E->nsp), *step = xmalloc(sizeof(u32) * E->nsp);
            mpz_set_u128(p, a);
            mpz_addmul_ui(p, E->Mz, (unsigned long)seg_start);
            mpz_add(p, p, R->P0);
            for (u32 i = 0; i < E->nsp; i++) {
                res[i] = (u32)mpz_fdiv_ui(p, E->q[i]);
                step[i] = mod_u128(E->M, E->q[i]);
            }
            for (u64 x = 0; x < seg_end - seg_start; x++) {
                bool expect = x + seg_start >= from && x + seg_start < to;
                for (u32 i = 0; i < E->nsp && expect; i++)
                    if (forb[i][res[i]]) expect = false;
                u32 j = (u32)(x >> 6);
                bool got = listed[j] && ((w->alive[j] >> (x & 63)) & 1);
                CHECK(got == expect, "sieve mismatch kind=%d depth=%d bits=%d unit=%" PRIu64
                      " line=%u pos=%" PRIu64, kind, depth, bits, u, k, x);
                if (got != expect) { x = seg_end; break; }
                alive_total += got;
                checked++;
                for (u32 i = 0; i < E->nsp; i++) {
                    res[i] += step[i];
                    if (res[i] >= E->q[i]) res[i] -= E->q[i];
                }
            }
            /* Survivors must also respect the lattice (exact range check). */
            free(res);
            free(step);
            free(listed);
        }
    }
    mpz_clear(p);
    for (u32 i = 0; i < E->nsp; i++) free(forb[i]);
    free(forb);
    printf("  sieve kind=%d depth=%2d bits=%3d S=%5u stamp=%4u lattice=%2u#: %" PRIu64 " positions, %" PRIu64 " alive\n",
           kind, depth, bits, sieve_limit, stamp_limit, E->lat_max, checked, alive_total);
    teardown_search();
    C = saved;
}

static void test_known_chains(void)
{
    /* Public chains (root, kind, length): the smallest known chains from
     * the pzktupel.de table and the repository's test roots. (The table's
     * smallest CC19 of the second kind is the second term of its CC20, so
     * the CC20 root stands for both.) */
    static const struct { const char *p; int kind, len; } T[] = {
        {"2", 1, 5}, {"89", 1, 6}, {"1122659", 1, 7}, {"19099919", 1, 8},
        {"85864769", 1, 9}, {"26089808579", 1, 10}, {"665043081119", 1, 11},
        {"554688278429", 1, 12}, {"4090932431513069", 1, 13},
        {"95405042230542329", 1, 14}, {"90616211958465842219", 1, 15},
        {"810433818265726529159", 1, 16}, {"2759832934171386593519", 1, 17},
        {"776208125345634679522109", 1, 18},
        {"27692774713034525184617669", 1, 19},
        {"0x3d3aa382c918303b5470bad", 1, 13},
        {"0x5062b474874cd337fe0f061aaef7c442d1", 1, 15},
        {"1531", 2, 5}, {"16651", 2, 7}, {"15514861", 2, 8}, {"857095381", 2, 9},
        {"205528443121", 2, 10}, {"1389122693971", 2, 11}, {"216857744866621", 2, 12},
        {"758083947856951", 2, 13}, {"107588900851484911", 2, 14},
        {"69257563144280941", 2, 15}, {"3203000719597029781", 2, 16},
        {"367957782368873752771", 2, 16}, {"8058978143544782179441", 2, 17},
        {"773377687199227745520601", 2, 18},
        {"75949683268775452969189499", 1, 20}, {"3352894966466100254851081", 2, 20},
    };
    scratch_t sc;
    scratch_init(&sc);
    mpz_t p, r, t;
    mpz_inits(p, r, t, NULL);
    for (size_t i = 0; i < sizeof T / sizeof T[0]; i++) {
        mpz_set_str(p, T[i].p, 0);
        int L = chain_forward(p, T[i].kind, is_prime_gmp, &sc, t);
        int k = chain_back(r, p, T[i].kind, is_prime_gmp, &sc, t);
        int Lf = chain_forward(p, T[i].kind, is_prp2, &sc, t);
        CHECK(L == T[i].len && k == 0, "chain %s kind %d: length %d back %d, expected %d root",
              T[i].p, T[i].kind, L, k, T[i].len);
        CHECK(Lf == L, "chain %s: fast length %d, GMP length %d", T[i].p, Lf, L);
        if (T[i].len >= 2) {
            /* The second term is not a root, and walks back to p. */
            mpz_set(t, p);
            chain_next(t, T[i].kind);
            mpz_t r2, t2;
            mpz_inits(r2, t2, NULL);
            int k2 = chain_back(r2, t, T[i].kind, is_prime_gmp, &sc, t2);
            CHECK(k2 == 1 && mpz_cmp(r2, p) == 0, "chain %s: walk back from the second term", T[i].p);
            mpz_clears(r2, t2, NULL);
        }
    }
    mpz_clears(p, r, t, NULL);
    scratch_clear(&sc);
}

/* Sweeps a small window around a public root and expects one report of it. */
static void test_find_root(const char *root_str, int kind, int len, int window_bits, int threads)
{
    mpz_t root;
    mpz_init_set_str(root, root_str, 0);
    int bits = (int)mpz_sizeinbase(root, 2);
    int pb = bits - window_bits;
    char *bin = mpz_get_str(NULL, 2, root);
    char *prefix = xmalloc((size_t)pb + 3);
    prefix[0] = '0';
    prefix[1] = 'b';
    memcpy(prefix + 2, bin, (size_t)pb);
    prefix[pb + 2] = 0;

    config_t saved = C;
    C.kind = kind;
    C.bits = bits;
    C.prefix = prefix;
    C.target = len;
    C.depth = len;
    C.log_min = len;
    C.sequential = true;
    C.threads = threads;
    C.sieve_only = false;
    C.checkpoint = NULL;
    C.time_limit = 0;
    g_collect = true;
    g_nfinds = 0;
    double t0 = now_sec();
    setup_search();
    bool complete = run_workers();
    char *want = mpz_get_str(NULL, 16, root);
    int hits = 0;
    for (int i = 0; i < g_nfinds; i++) {
        if (!strcmp(g_finds[i].hex, want) && g_finds[i].len == len) hits++;
        free(g_finds[i].hex);
    }
    printf("  find CC%d%c 0x%s in a 2^%d window (%d bits, lattice %u#): %d report(s), %d chain(s) total, %.2fs\n",
           len, kind == 1 ? 'a' : 'b', want, window_bits, bits, g_eng.lat_max, hits, g_nfinds, now_sec() - t0);
    CHECK(complete, "sweep did not complete");
    CHECK(hits == 1, "root 0x%s reported %d times", want, hits);
    teardown_search();
    g_collect = false;
    g_nfinds = 0;
    C = saved;
    free(want);
    free(bin);
    free(prefix);
    mpz_clear(root);
}

static int run_tests(void)
{
    double t0 = now_sec();
    printf("%s %s self-test\n", V40_NAME, V40_VERSION);
    printf("[1] base-2 strong probable-prime test (Montgomery vs GMP)\n");
    test_prp();
    printf("[2] forbidden residues vs brute force\n");
    test_forbidden();
    printf("[3] public chains: lengths and roots\n");
    test_known_chains();
    printf("[4] lattice and sieve vs direct residue checks\n");
    test_sieve_config(1, 10, 40, NULL, 2000, 300, 16, 97, 12);
    test_sieve_config(2, 10, 40, NULL, 2000, 300, 16, 97, 12);
    test_sieve_config(1, 18, 64, "0b1010", 500, 0, 32, 97, 6);        /* list phase only  */
    test_sieve_config(2, 18, 64, "0b1100", 500, 500, 32, 97, 6);      /* stamp phase only */
    test_sieve_config(1, 6, 52, "0b11", 1500, 200, 8, 13, 10);        /* short depth      */
    test_sieve_config(2, 5, 60, "0b1011", SIEVE_LIMIT_MAX, 300, 16, 13, 4);  /* largest primes */
    test_sieve_config(2, 14, 100, "0b10110111", 2500, 300, 64, 97, 4);
    test_sieve_config(1, 12, 140, "0b1" "0110111001011010110001110100101011100101100011101010010111"
                      "00101101010111001110101010110100111010110", 2000, 300, 64, 97, 4);  /* wide */
    printf("[5] end-to-end sweeps around public roots\n");
    test_find_root("3203000719597029781", 2, 16, 32, 4);
    test_find_root("367957782368873752771", 2, 16, 30, 4);
    test_find_root("0x3d3aa382c918303b5470bad", 1, 13, 32, 4);
    test_find_root("0x5062b474874cd337fe0f061aaef7c442d1", 1, 15, 30, 4);   /* 135 bits: wide */
    test_find_root("776208125345634679522109", 1, 18, 30, 4);
    printf("%s: %d failure(s), %.1f s\n", g_fail ? "FAILED" : "ALL TESTS PASSED", g_fail, now_sec() - t0);
    return g_fail ? 1 : 0;
}

/* ======================================================================
 * Command line
 * ====================================================================== */

static void usage(void)
{
    printf(
        "%s %s - Cunningham chain search (first or second kind)\n"
        "\n"
        "Usage: %s [options]\n"
        "\n"
        "Search space\n"
        "  --kind 1|2              1: p, 2p+1, ... (CCna)   2: p, 2p-1, ... (CCnb)   [1]\n"
        "  --bits N                band [2^(N-1), 2^N - 1]                           [89]\n"
        "  --prefix, -p 0b1...     only numbers whose top bits are this prefix (as v34)\n"
        "  --bits-min A --bits-max B   hunt over the bands A..B\n"
        "\n"
        "Chains\n"
        "  --target T              length of a target find (CRITICAL FIND line)       [18]\n"
        "  --depth D               chain terms the sieve keeps free of small primes   [T]\n"
        "  --line-depth L          same as --depth L+1 (v34 meaning)\n"
        "  --log, -l R             report chains with at least R terms               [6, <= target]\n"
        "\n"
        "Mode\n"
        "  --sequential, -s        sweep every unit in order (complete, checkpointed)\n"
        "                          default: hunt random units until --time or a signal\n"
        "  --checkpoint FILE       sweep checkpoint (needs -o FILE); --resume continues from it\n"
        "  --ckpt-interval SECS    checkpoint period                                  [60]\n"
        "  --time SECS             stop after SECS (both modes)\n"
        "  --seed N                hunt random seed, decimal (printed at start)      [random]\n"
        "  --uniform-bands         hunt: pick bands with equal probability (default: by width)\n"
        "\n"
        "Output\n"
        "  --output, -o FILE       append finds as 'CC<len><a|b> 0x<hex>'\n"
        "  --report, -r SECS       status line period, 0 = off                       [10]\n"
        "  --quiet                 no banner or status lines\n"
        "\n"
        "Tuning\n"
        "  --threads N             worker threads                                    [all CPUs]\n"
        "  --deep-sieve S          sieve primes up to S (128..100000)                 [20000]\n"
        "  --stamp-limit X         primes up to X are stamped as periodic masks       [300]\n"
        "  --seg-words W           segment length in 64-bit words (64..65536)         [2048]\n"
        "  --lattice-max-prime P   largest lattice prime (2..97)                      [97]\n"
        "  --min-line-bits B       keep at least 2^B positions per line               [14]\n"
        "  --sieve-only            count sieve survivors only (benchmark, no checkpoint)\n"
        "\n"
        "  --test                  run the self-tests\n"
        "  --version\n"
        "\n"
        "Completeness: --sequential reports every chain of length >= max(R, D) whose\n"
        "root is in the range, once; D <= T is required. Shorter chains (R <= len < D)\n"
        "are reported when seen.\n",
        V40_NAME, V40_VERSION, V40_NAME);
}

static long parse_long(const char *opt, const char *s, long lo, long hi)
{
    char *end;
    errno = 0;
    long v = strtol(s, &end, 0);
    if (errno || *end || v < lo || v > hi) die("%s: expected an integer in %ld..%ld, got '%s'", opt, lo, hi, s);
    return v;
}

static double parse_double(const char *opt, const char *s, double lo, double hi)
{
    char *end;
    errno = 0;
    double v = strtod(s, &end);
    if (errno || *end || !(v >= lo && v <= hi)) die("%s: expected a number in %g..%g, got '%s'", opt, lo, hi, s);
    return v;
}

int main(int argc, char **argv)
{
    if (GMP_NUMB_BITS != 64 || sizeof(unsigned long) != 8) die("needs 64-bit GMP limbs and 64-bit long");
    init_primes();

    memset(&C, 0, sizeof C);
    C.kind = 1;
    C.bits = 89;
    C.target = 18;
    C.depth = 0;
    C.log_min = 6;
    C.ckpt_interval = 60;
    C.report = 10;
    C.sieve_limit = SIEVE_LIMIT_DEF;
    C.stamp_limit = STAMP_LIMIT_DEF;
    C.seg_words = SEG_WORDS_DEF;
    C.lattice_cap = LATTICE_PRIME_CAP;
    C.min_line_bits = 14;
    long nproc = sysconf(_SC_NPROCESSORS_ONLN);
    C.threads = nproc > 0 ? (int)nproc : 1;
    bool test = false;

    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
#define NEXT() (i + 1 < argc ? argv[++i] : (die("%s needs a value", a), ""))
        if (!strcmp(a, "--kind")) C.kind = (int)parse_long(a, NEXT(), 1, 2);
        else if (!strcmp(a, "--bits")) C.bits = (int)parse_long(a, NEXT(), BITS_MIN, BITS_MAX);
        else if (!strcmp(a, "--bits-min")) C.bits_min = (int)parse_long(a, NEXT(), BITS_MIN, BITS_MAX);
        else if (!strcmp(a, "--bits-max")) C.bits_max = (int)parse_long(a, NEXT(), BITS_MIN, BITS_MAX);
        else if (!strcmp(a, "--prefix") || !strcmp(a, "-p")) C.prefix = NEXT();
        else if (!strcmp(a, "--target")) C.target = (int)parse_long(a, NEXT(), 1, MAX_CHAIN);
        else if (!strcmp(a, "--depth")) C.depth = (int)parse_long(a, NEXT(), 1, MAX_CHAIN);
        else if (!strcmp(a, "--line-depth")) C.depth = (int)parse_long(a, NEXT(), 0, MAX_CHAIN - 1) + 1;
        else if (!strcmp(a, "--log") || !strcmp(a, "-l")) { C.log_min = (int)parse_long(a, NEXT(), 1, MAX_CHAIN); C.log_set = true; }
        else if (!strcmp(a, "--threads")) C.threads = (int)parse_long(a, NEXT(), 1, 4096);
        else if (!strcmp(a, "--sequential") || !strcmp(a, "-s")) C.sequential = true;
        else if (!strcmp(a, "--checkpoint")) C.checkpoint = NEXT();
        else if (!strcmp(a, "--resume")) C.resume = true;
        else if (!strcmp(a, "--ckpt-interval")) C.ckpt_interval = parse_double(a, NEXT(), 0.1, 1e9);
        else if (!strcmp(a, "--output") || !strcmp(a, "-o")) C.output = NEXT();
        else if (!strcmp(a, "--report") || !strcmp(a, "-r")) C.report = parse_double(a, NEXT(), 0, 1e9);
        else if (!strcmp(a, "--quiet")) C.quiet = true;
        else if (!strcmp(a, "--sieve-only")) C.sieve_only = true;
        else if (!strcmp(a, "--deep-sieve")) C.sieve_limit = (u32)parse_long(a, NEXT(), SIEVE_LIMIT_MIN, SIEVE_LIMIT_MAX);
        else if (!strcmp(a, "--stamp-limit")) C.stamp_limit = (u32)parse_long(a, NEXT(), 0, SIEVE_LIMIT_MAX);
        else if (!strcmp(a, "--seg-words")) C.seg_words = (u32)parse_long(a, NEXT(), 64, SEG_WORDS_MAX);
        else if (!strcmp(a, "--lattice-max-prime")) C.lattice_cap = (u32)parse_long(a, NEXT(), 2, LATTICE_PRIME_CAP);
        else if (!strcmp(a, "--min-line-bits")) C.min_line_bits = parse_double(a, NEXT(), 0, 62);
        else if (!strcmp(a, "--time")) C.time_limit = parse_double(a, NEXT(), 0, 1e12);
        else if (!strcmp(a, "--seed")) {
            const char *v = NEXT();
            if (!parse_u64_dec(v, &C.seed)) die("--seed takes decimal digits without a leading zero, not '%s'", v);
            C.seed_set = true;
        }
        else if (!strcmp(a, "--uniform-bands")) C.uniform_bands = true;
        else if (!strcmp(a, "--test")) test = true;
        else if (!strcmp(a, "--version")) { printf("%s %s\n", V40_NAME, V40_VERSION); return 0; }
        else if (!strcmp(a, "--help") || !strcmp(a, "-h")) { usage(); return 0; }
        else die("unknown option '%s' (see --help)", a);
#undef NEXT
    }

    if (test) {
        C.report = 0;
        C.quiet = true;
        C.seed = 40;
        C.sieve_limit = SIEVE_LIMIT_DEF;
        return run_tests();
    }

    if (C.depth == 0) C.depth = C.target;
    if (C.depth > C.target) die("--depth %d exceeds --target %d: chains of the target length would be sieved out",
                                C.depth, C.target);
    if (C.bits_min || C.bits_max) {
        if (C.sequential) die("--bits-min/--bits-max are for hunting; sweep one band with --bits and --prefix");
        if (!C.bits_min || !C.bits_max || C.bits_min > C.bits_max) die("give both --bits-min and --bits-max, min <= max");
        if (C.prefix) die("--prefix and --bits-min/--bits-max cannot be combined");
        C.bits = C.bits_min;
    } else {
        C.bits_min = C.bits_max = C.bits;
    }
    if (C.resume && !C.checkpoint) die("--resume needs --checkpoint FILE");
    if (C.checkpoint && !C.sequential) die("--checkpoint is for --sequential sweeps");
    if (C.sieve_only && C.checkpoint)
        die("--sieve-only tests no candidate (a benchmark) and cannot be combined with --checkpoint");
    if (C.checkpoint && !C.output)
        die("--checkpoint needs --output FILE: the checkpoint vouches for the finds written there");
    if (!C.log_set && C.log_min > C.target) C.log_min = C.target;
    if (C.log_min > C.target)
        fprintf(stderr, "warning: --log %d is above --target %d: chains of %d to %d terms are not reported\n",
                C.log_min, C.target, C.target, C.log_min - 1);
    if (!C.seed_set && getentropy(&C.seed, sizeof C.seed) != 0)
        C.seed = (u64)time(NULL) ^ ((u64)getpid() << 32) ^ (u64)(now_sec() * 1e6);
    if (C.output && C.checkpoint) {
        char *po = canonical_path(C.output), *pc = canonical_path(C.checkpoint);
        bool same = po && pc && !strcmp(po, pc);
        struct stat so, sc;
        if (stat(C.output, &so) == 0 && stat(C.checkpoint, &sc) == 0)
            same = same || (so.st_dev == sc.st_dev && so.st_ino == sc.st_ino);
        free(po);
        free(pc);
        if (same) die("--output and --checkpoint name the same file");
    }

    setup_search();
    if (!C.quiet) print_setup();

    ckpt_t ck;
    memset(&ck, 0, sizeof ck);
    if (C.checkpoint) {
        /* One run per checkpoint: the lock lasts until the process ends. */
        char *lk = xsprintf("%s.lock", C.checkpoint);
        const int lfd = open(lk, O_RDWR | O_CREAT, 0644);
        if (lfd < 0 || flock(lfd, LOCK_EX | LOCK_NB) != 0)
            die("checkpoint %s is in use by another run (lock file %s)", C.checkpoint, lk);
        free(lk);
        /* Fail now, not at the first checkpoint, when its directory is not writable. */
        char *tmp = xsprintf("%s.XXXXXX", C.checkpoint);
        const int fd = mkstemp(tmp);
        if (fd < 0) die("cannot create files next to checkpoint %s: %s", C.checkpoint, strerror(errno));
        close(fd);
        unlink(tmp);
        free(tmp);
        if (C.resume) read_checkpoint(&ck);
    }
    if (C.output) {
        g_head = xsprintf("# %s %s kind=%d target=CC%d depth=%d bits=%d%s%s log>=%d sieve=%u lattice=%u# %s%s",
                          V40_NAME, V40_VERSION, C.kind, C.target, C.depth, C.bits, C.prefix ? " prefix=" : "",
                          C.prefix ? C.prefix : "", C.log_min, g_eng.sieve_limit, g_eng.lat_max,
                          C.sequential ? "sweep" : "hunt", C.sieve_only ? " sieve-only" : "");
        open_output(&ck);
        char *hdr = C.resume ? xsprintf("%s started=%ld resumed=%" PRIu64 "\n", g_head, (long)time(NULL), ck.next)
                  : C.sequential ? xsprintf("%s started=%ld\n", g_head, (long)time(NULL))
                                 : xsprintf("%s seed=%" PRIu64 " started=%ld\n", g_head, C.seed, (long)time(NULL));
        out_puts(hdr);
        out_flush();
        free(hdr);
        if (atomic_load(&g_io_failed)) return 3;
    }

    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sigemptyset(&sa.sa_mask);
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);

    if (C.sequential) {
        if (C.resume) {
            g_resume_from = ck.next;
            if (!C.quiet) printf("Resuming at unit %" PRIu64 " of %" PRIu64 "\n", g_resume_from, g_total_units);
        }
        atomic_store(&g_next_unit, g_resume_from);
    }
    double t0 = now_sec();
    bool complete = run_workers();
    const bool ok = finish_run(now_sec() - t0, complete);
    free(ck.out_path);
    free(g_out_path);
    free(g_head);
    teardown_search();
    return ok ? 0 : 3;
}
