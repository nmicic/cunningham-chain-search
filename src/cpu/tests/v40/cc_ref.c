/*
 * cc_ref.c - brute-force reference for Cunningham chain searches.
 *
 * Simple on purpose: it shares no code with the search engines and is used
 * to check their output.
 *
 *   cc_ref --kind 1|2 --bits B [--prefix 0b1...] --target T [--threads N]
 *       Enumerates the range (as the engines define it: the B-bit band, or
 *       the part of it that starts with the prefix) and prints every chain
 *       root p in it whose chain has at least T terms, as
 *       "CC<len><a|b> 0x<root>", sorted by root. Method: a wheel of the
 *       primes 2..19, trial division of the first T terms by 23..997, then
 *       mpz_probab_prime_p(n, 25) on every term and on the predecessor.
 *       Needs 1000 < start of range and end of range < 2^128.
 *
 *   cc_ref --verify FILE [--kind 1|2] [--bits B [--prefix 0b1...]] [--target T]
 *       Checks an engine output file. Empty lines and lines starting with
 *       '#' are skipped; every other line must be exactly
 *       "CC<len><a|b> 0x<hex>" (len 1..1000 without a leading zero, at least
 *       one hex digit, nothing after them but an optional \r), and the number
 *       must be a chain root (its predecessor is not prime) whose chain has
 *       exactly <len> terms, of the kind its letter says. Prints the distinct
 *       roots that lie in the range (every root when no --bits is given) with
 *       len >= T, sorted, in the same format. Exit status 1 when a line is
 *       wrong.
 *
 * First kind (letter a): p, 2p+1, 4p+3, ...  Second kind (b): p, 2p-1, 4p-3, ...
 *
 * Build: gcc -O2 -Wall -o cc_ref cc_ref.c -lgmp -lpthread
 */

#include <gmp.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

#define WHEEL       9699690u        /* 2*3*5*7*11*13*17*19 */
#define TRIAL_MAX   997u
#define MAX_LEN     64
#define REPS        25

static void die(const char *msg)
{
    fprintf(stderr, "cc_ref: %s\n", msg);
    exit(2);
}

/* ---------- chains ---------- */

static bool is_prime(const mpz_t n) { return mpz_probab_prime_p(n, REPS) > 0; }

static void next_term(mpz_t t, int kind)
{
    mpz_mul_2exp(t, t, 1);
    if (kind == 1) mpz_add_ui(t, t, 1);
    else mpz_sub_ui(t, t, 1);
}

/* Number of primes p, next(p), next(next(p)), ... */
static int chain_length(const mpz_t p, int kind)
{
    mpz_t t;
    mpz_init_set(t, p);
    int n = 0;
    while (n < MAX_LEN && is_prime(t)) {
        n++;
        next_term(t, kind);
    }
    mpz_clear(t);
    return n;
}

/* p is a root when its predecessor (p-1)/2 or (p+1)/2 is not a prime. */
static bool is_root(const mpz_t p, int kind)
{
    mpz_t q;
    mpz_init(q);
    if (kind == 1) mpz_sub_ui(q, p, 1);
    else mpz_add_ui(q, p, 1);
    bool root = true;
    if (mpz_even_p(q)) {
        mpz_tdiv_q_2exp(q, q, 1);
        root = !is_prime(q);
    }
    mpz_clear(q);
    return root;
}

/* ---------- ranges (same definition as the engines) ---------- */

static void range_of(int bits, const char *prefix, mpz_t lo, mpz_t hi)
{
    mpz_t bmin, bmax;
    mpz_inits(bmin, bmax, NULL);
    mpz_setbit(bmin, bits - 1);
    mpz_setbit(bmax, bits);
    mpz_sub_ui(bmax, bmax, 1);
    mpz_set(lo, bmin);
    mpz_set(hi, bmax);
    if (prefix) {
        if (strncmp(prefix, "0b1", 3) != 0) die("--prefix must look like 0b1...");
        int n = (int)strlen(prefix + 2);
        if (n > bits) die("--prefix is longer than --bits");
        mpz_t v;
        mpz_init(v);
        if (mpz_set_str(v, prefix + 2, 2) != 0) die("--prefix is not binary");
        mpz_mul_2exp(lo, v, bits - n);
        mpz_add_ui(v, v, 1);
        mpz_mul_2exp(hi, v, bits - n);
        mpz_sub_ui(hi, hi, 1);
        if (mpz_cmp(lo, bmin) < 0) mpz_set(lo, bmin);
        if (mpz_cmp(hi, bmax) > 0) mpz_set(hi, bmax);
        mpz_clear(v);
    }
    mpz_clears(bmin, bmax, NULL);
}

/* ---------- found roots ---------- */

typedef struct { mpz_t p; int len, kind; } root_t;
static root_t *g_roots;
static size_t g_nroots, g_cap;
static pthread_mutex_t g_lock = PTHREAD_MUTEX_INITIALIZER;

static void add_root(const mpz_t p, int len, int kind)
{
    pthread_mutex_lock(&g_lock);
    if (g_nroots == g_cap) {
        g_cap = g_cap ? 2 * g_cap : 256;
        g_roots = realloc(g_roots, g_cap * sizeof *g_roots);
        if (!g_roots) die("out of memory");
    }
    mpz_init_set(g_roots[g_nroots].p, p);
    g_roots[g_nroots].len = len;
    g_roots[g_nroots].kind = kind;
    g_nroots++;
    pthread_mutex_unlock(&g_lock);
}

static int cmp_root(const void *a, const void *b)
{
    const root_t *x = a, *y = b;
    int c = mpz_cmp(x->p, y->p);
    return c ? c : x->kind - y->kind;
}

/* Sorts, drops repeats, prints. */
/* Prints the distinct roots; false when stdout cannot be written. */
static bool print_roots(void)
{
    qsort(g_roots, g_nroots, sizeof *g_roots, cmp_root);
    for (size_t i = 0; i < g_nroots; i++) {
        if (i > 0 && cmp_root(&g_roots[i], &g_roots[i - 1]) == 0) continue;
        char *hex = mpz_get_str(NULL, 16, g_roots[i].p);
        printf("CC%d%c 0x%s\n", g_roots[i].len, g_roots[i].kind == 1 ? 'a' : 'b', hex);
        free(hex);
    }
    return fflush(stdout) == 0 && !ferror(stdout);
}

/* ---------- enumeration ---------- */

static int g_kind, g_target;
static u128 g_lo, g_hi;                 /* inclusive */
static u32 g_trial[200], g_ntrial;      /* primes 23..997 */
static u8 *g_forb[200];                 /* forbidden residues of p mod each trial prime */
static u32 *g_wres, g_nwres;            /* allowed residues mod WHEEL */
static u16 *g_wmod;                     /* [g_nwres][g_ntrial]: residue mod trial prime, or NULL */
static u128 g_block0;                   /* wheel blocks: [g_block0, g_block0 + g_nblocks) */
static u64 g_nblocks;
static _Atomic u64 g_next;
#define CHUNK 256                       /* blocks per work item */

/* Forbidden residues of p mod q for chains of `depth` terms (q odd prime). */
static void forbidden(u32 q, int kind, int depth, u8 *f)
{
    memset(f, 0, q);
    for (u32 x = 0; x < q; x++) {
        u64 t = x;
        for (int i = 0; i < depth; i++) {
            if (t % q == 0) f[x] = 1;
            t = kind == 1 ? (2 * t + 1) % q : (2 * t + q - 1) % q;
        }
    }
}

static void *enum_worker(void *arg)
{
    (void)arg;
    u32 bb[200];
    mpz_t p;
    mpz_init(p);
    for (;;) {
        u64 c = atomic_fetch_add(&g_next, CHUNK);
        if (c >= g_nblocks) break;
        u64 cend = c + CHUNK < g_nblocks ? c + CHUNK : g_nblocks;
        u128 base = (g_block0 + c) * WHEEL;
        for (u32 j = 0; j < g_ntrial; j++) bb[j] = (u32)(base % g_trial[j]);
        for (u64 b = c; b < cend; b++) {
            for (u32 i = 0; i < g_nwres; i++) {
                u128 v = base + g_wres[i];            /* may wrap past 2^128: then v < g_lo */
                if (v < g_lo || v > g_hi) continue;
                bool ok = true;
                for (u32 j = 0; j < g_ntrial && ok; j++) {
                    u32 q = g_trial[j];
                    u32 rm = g_wmod ? g_wmod[(size_t)i * g_ntrial + j] : g_wres[i] % q;
                    u32 x = bb[j] + rm;
                    if (x >= q) x -= q;
                    ok = !g_forb[j][x];
                }
                if (!ok) continue;
                mpz_set_ui(p, (unsigned long)(u64)(v >> 64));
                mpz_mul_2exp(p, p, 64);
                mpz_add_ui(p, p, (unsigned long)(u64)v);
                int len = chain_length(p, g_kind);
                if (len >= g_target && is_root(p, g_kind)) add_root(p, len, g_kind);
            }
            base += WHEEL;
            for (u32 j = 0; j < g_ntrial; j++) {
                u32 x = bb[j] + WHEEL % g_trial[j];
                bb[j] = x >= g_trial[j] ? x - g_trial[j] : x;
            }
        }
    }
    mpz_clear(p);
    return NULL;
}

static int run_enumerate(int kind, int bits, const char *prefix, int target, int threads)
{
    if (target < 1 || target > 40) die("--target must be 1..40");
    mpz_t lo, hi, t;
    mpz_inits(lo, hi, t, NULL);
    range_of(bits, prefix, lo, hi);
    if (mpz_cmp_ui(lo, 1000) <= 0) die("the range must start above 1000");
    if (mpz_sizeinbase(hi, 2) > 128) die("the range must end below 2^128");
    g_kind = kind;
    g_target = target;
    mpz_tdiv_q_2exp(t, lo, 64);
    g_lo = ((u128)mpz_get_ui(t) << 64) | (u64)mpz_getlimbn(lo, 0);
    mpz_tdiv_q_2exp(t, hi, 64);
    g_hi = ((u128)mpz_get_ui(t) << 64) | (u64)mpz_getlimbn(hi, 0);

    /* Wheel residues: odd (p even is never prime), and allowed mod 3..19. */
    static const u32 wp[] = {3, 5, 7, 11, 13, 17, 19};
    u8 *wf[7];
    for (int i = 0; i < 7; i++) {
        wf[i] = malloc(wp[i]);
        forbidden(wp[i], kind, target, wf[i]);
    }
    g_wres = malloc(sizeof(u32) * WHEEL / 2);
    g_nwres = 0;
    for (u32 r = 1; r < WHEEL; r += 2) {
        bool ok = true;
        for (int i = 0; i < 7 && ok; i++) ok = !wf[i][r % wp[i]];
        if (ok) g_wres[g_nwres++] = r;
    }
    for (int i = 0; i < 7; i++) free(wf[i]);

    g_ntrial = 0;
    for (u32 q = 23; q <= TRIAL_MAX; q += 2) {
        bool pr = true;
        for (u32 d = 3; d * d <= q && pr; d += 2) pr = q % d != 0;
        if (!pr) continue;
        g_trial[g_ntrial] = q;
        g_forb[g_ntrial] = malloc(q);
        forbidden(q, kind, target, g_forb[g_ntrial]);
        g_ntrial++;
    }
    g_wmod = NULL;
    if ((u64)g_nwres * g_ntrial <= (u64)64 << 20) {
        g_wmod = malloc(sizeof(u16) * (size_t)g_nwres * g_ntrial);
        for (u32 i = 0; i < g_nwres; i++)
            for (u32 j = 0; j < g_ntrial; j++)
                g_wmod[(size_t)i * g_ntrial + j] = (u16)(g_wres[i] % g_trial[j]);
    }

    g_block0 = g_lo / WHEEL;
    u128 nblocks = g_hi / WHEEL - g_block0 + 1;
    if (nblocks > (u128)1 << 50) die("the range is too large to enumerate");
    g_nblocks = (u64)nblocks;
    atomic_store(&g_next, 0);
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)threads);
    for (int i = 0; i < threads; i++) pthread_create(&th[i], NULL, enum_worker, NULL);
    for (int i = 0; i < threads; i++) pthread_join(th[i], NULL);
    free(th);
    const bool printed = print_roots();
    fprintf(stderr, "cc_ref: kind %d, %d bits%s%s, target %d: %zu root(s), %u wheel residues\n",
            kind, bits, prefix ? ", prefix " : "", prefix ? prefix : "", target, g_nroots, g_nwres);
    mpz_clears(lo, hi, t, NULL);
    if (!printed) {
        fprintf(stderr, "cc_ref: cannot write the roots to stdout\n");
        return 2;
    }
    return 0;
}

/* ---------- verification of engine output ---------- */

/* Reads one line into buf, without its newline. Returns its length, -1 at the
 * end of the file, or -2 when the line does not fit in buf or holds a NUL
 * byte (the rest of the line is read and dropped). */
static long read_line(FILE *f, char *buf, size_t size)
{
    size_t n = 0;
    bool bad = false;
    int c;
    while ((c = getc(f)) != EOF && c != '\n') {
        if (c == 0 || n + 1 >= size) bad = true;
        else buf[n++] = (char)c;
    }
    buf[n] = 0;
    if (c == EOF && n == 0 && !bad) return -1;
    return bad ? -2 : (long)n;
}

/* A find record is exactly "CC<len><a|b> 0x<hex>": len 1..1000 without a
 * leading zero, at least one hex digit and nothing after them. Returns the
 * hex digits, or NULL when s is not a record. */
static const char *parse_record(const char *s, int *len, int *kind)
{
    if (strncmp(s, "CC", 2) != 0) return NULL;
    s += 2;
    size_t nd = strspn(s, "0123456789");
    if (nd < 1 || nd > 4 || s[0] == '0') return NULL;
    *len = atoi(s);
    if (*len > 1000) return NULL;
    s += nd;
    if (*s != 'a' && *s != 'b') return NULL;
    *kind = *s++ == 'a' ? 1 : 2;
    if (strncmp(s, " 0x", 3) != 0) return NULL;
    s += 3;
    size_t nh = strspn(s, "0123456789abcdefABCDEF");
    return nh > 0 && s[nh] == 0 ? s : NULL;
}

static int run_verify(const char *file, int kind, int bits, const char *prefix, int target)
{
    FILE *f = fopen(file, "r");
    if (!f) die("cannot open the --verify file");
    mpz_t lo, hi, p;
    mpz_inits(lo, hi, p, NULL);
    if (bits) range_of(bits, prefix, lo, hi);
    char line[4096];
    long nlines = 0, bad = 0, below = 0, above = 0, inside = 0, comments = 0, empty = 0;
    long n;
    while ((n = read_line(f, line, sizeof line)) != -1) {
        if (n == -2) {
            fprintf(stderr, "BAD (format): longer than %d bytes or holds a NUL byte: %.60s...\n",
                    (int)sizeof line - 1, line);
            nlines++;
            bad++;
            continue;
        }
        if (n > 0 && line[n - 1] == '\r') line[--n] = 0;
        if (n == 0) { empty++; continue; }
        if (line[0] == '#') { comments++; continue; }
        nlines++;
        int len, k;
        const char *hex = parse_record(line, &len, &k);
        if (!hex) {
            fprintf(stderr, "BAD (format): %s\n", line);
            bad++;
            continue;
        }
        if (kind && k != kind) {
            fprintf(stderr, "BAD (kind): %s\n", line);
            bad++;
            continue;
        }
        mpz_set_str(p, hex, 16);
        int L = chain_length(p, k);
        bool root = is_root(p, k);
        if (L != len || !root) {
            fprintf(stderr, "BAD: %s  actual length %d, %s\n", line, L, root ? "root" : "not a root");
            bad++;
            continue;
        }
        if (bits && mpz_cmp(p, lo) < 0) { below++; continue; }
        if (bits && mpz_cmp(p, hi) > 0) { above++; continue; }
        inside++;
        if (L >= target) add_root(p, L, k);
    }
    if (ferror(f)) die("cannot read the --verify file");
    fclose(f);
    const bool printed = print_roots();
    fprintf(stderr, "cc_ref verify %s: %ld chain line(s), %ld bad, %ld in range, %ld below, %ld above"
            " (skipped: %ld empty, %ld comment line(s))\n",
            file, nlines, bad, inside, below, above, empty, comments);
    mpz_clears(lo, hi, p, NULL);
    if (!printed) {
        fprintf(stderr, "cc_ref: cannot write the roots to stdout\n");
        return 2;
    }
    return bad ? 1 : 0;
}

int main(int argc, char **argv)
{
    int kind = 0, bits = 0, target = 0, threads = 1;
    const char *prefix = NULL, *verify = NULL;
    long np = sysconf(_SC_NPROCESSORS_ONLN);
    if (np > 0) threads = (int)np;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        const char *v = i + 1 < argc ? argv[i + 1] : NULL;
        if (!strcmp(a, "--kind") && v) { kind = atoi(v); i++; }
        else if (!strcmp(a, "--bits") && v) { bits = atoi(v); i++; }
        else if (!strcmp(a, "--prefix") && v) { prefix = v; i++; }
        else if (!strcmp(a, "--target") && v) { target = atoi(v); i++; }
        else if (!strcmp(a, "--threads") && v) { threads = atoi(v); i++; }
        else if (!strcmp(a, "--verify") && v) { verify = v; i++; }
        else {
            fprintf(stderr, "usage: cc_ref --kind 1|2 --bits B [--prefix 0b1...] --target T [--threads N]\n"
                            "       cc_ref --verify FILE [--kind 1|2] [--bits B [--prefix 0b1...]] [--target T]\n");
            return 2;
        }
    }
    if (kind != 0 && kind != 1 && kind != 2) die("--kind must be 1 or 2");
    if (bits && (bits < 11 || bits > 1024)) die("--bits must be 11..1024");
    if (threads < 1) threads = 1;
    if (verify) return run_verify(verify, kind, bits, prefix, target);
    if (!kind || !bits || !target) die("give --kind, --bits and --target (or --verify FILE)");
    return run_enumerate(kind, bits, prefix, target, threads);
}
