/*
 * nfds_core.c — the NFDS individual-based simulation, shared by v2_r and v2_julia.
 * See nfds_core.h for the interface and why this file exists.
 *
 * ── THE MODEL, ONE SIMULATED MONTH (= one bacterial generation) ────────────────
 *   A. Count every genotype g in every deme d:            N_d = Σ_g n_gd
 *   B. NFDS fitness   F_gd = exp( Σ_l G_gl · s_l · (e_ld − f_ld) )
 *        f_ld = current frequency of gene l in deme d, e_ld = its pre-vaccine
 *        frequency, s_l = log(1 + fSelected) for the strong loci and
 *        log(1 + wSelected) for the rest.  A gene that is now rarer than
 *        before the vaccine raises its carriers' fitness (and vice versa).
 *   C. Every host gets an age drawn from its deme's observed age distribution.
 *   D. Vaccine factor  V = Π_v (1 − vSel_v)^(u_vd · VT_gv · covered_v(age, t))
 *   E. Expected offspring  λ_i = F_gd · V · (1 − migration) · K_d / N_d
 *        K_d / N_d is the density regulation that holds deme d near its
 *        carrying capacity K_d.  Then, per bacterium:
 *        1. IMMUNITY CLEARANCE (new, x_m): with probability x_m the host's
 *           immune response clears the bacterium before it transmits -> 0
 *           offspring.  A fixed probability, the same for every strain/host.
 *        2. PARETO TRANSMISSION (new, paretoAlpha): offspring ~ Poisson(λ_i · W),
 *           W ~ Pareto(shape α, scale (α−1)/α) so that E[W] = 1.  The mean stays
 *           λ_i (density regulation unchanged) but the spread is heavy-tailed:
 *           most bacteria transmit little and a few "super-spread".  Smaller α
 *           = heavier tail; α -> infinity gives the plain Poisson model.
 *           (Replaces the Negative-Binomial draw controlled by coInf before.)
 *   F. Hosts of the next generation.  Each parent's offspring travel together
 *      as one "burst" into one host.  Bursts are placed in random order.  With
 *      probability q = coInf/(1+coInf) a burst lands in a host already
 *      infected this month in the same deme (co-infection); otherwise it
 *      starts a new host.  Every host has a STRAIN CEILING C (see below); a
 *      burst of a strain the host already carries always joins, a new strain
 *      joins only while the host carries fewer than C strains, otherwise the
 *      burst is BLOCKED and lost (it fails to establish).
 *   G. Hosts travel between demes (mWithin); outside bacteria immigrate.
 *   H. In survey months, sample as many bacteria per deme as were sequenced
 *      and count them by summary class.
 *
 * ── STRAIN CEILING (new, lambdaC) ─────────────────────────────────────────────
 *   Pneumococcal carriers usually hold one serotype and sometimes two or more;
 *   the number of co-colonising strains per host is small and varies between
 *   hosts:
 *     J Clin Microbiol (2011), https://doi.org/10.1128/jcm.00157-11
 *     Nat Microbiol (2022),   https://doi.org/10.1038/s41564-022-01238-1
 *   The ceiling is therefore random per host:
 *       C = 1 + floor(X),   X ~ Exponential(mean λ_c),
 *   so every host can carry at least one strain; λ_c = 0 means no co-infection
 *   at all.  λ_c itself has a Poisson(mean 2) prior: the ABC fits an auxiliary
 *   lambdaC_q ~ U(0, 1) and λ_c = Poisson(2)-quantile(lambdaC_q), which gives
 *   λ_c exactly a Poisson(2) prior with BRREWABC's uniform-only priors.
 *
 * ── SPEED (why this is fast) ──────────────────────────────────────────────────
 *   - One pass over the bacteria per month does fitness, clearance, Pareto
 *     and Poisson draws together (no intermediate vectors).
 *   - Genes are stored sparsely per genotype, so step B costs Σ(genes carried)
 *     instead of nG × nL.
 *   - Categorical draws (host age, immigrant genotype, immigrant deme) use
 *     Walker/Vose alias tables: O(1) per draw instead of a search.
 *   - The vaccine factor is computed once per HOST and VT profile, not per
 *     bacterium.
 *   - Random numbers: xoshiro256++ (fast, high quality); Poisson by inversion
 *     for small means and Hörmann's PTRS for large means; Binomial by
 *     inversion / Hörmann's BTRS.
 *   - Work arrays are malloc'ed once per run; the OS only maps pages that are
 *     actually touched, so the 11·k capacity costs no real memory.
 *   - With an observed statistic and a finite eps, the run stops at the first
 *     survey month whose running distance already reaches eps (the run would
 *     be rejected by the ABC anyway, because distances only add up).
 */
#include "nfds_core.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define EB 512   /* block size of the vectorised offspring step */

/* ═══ Random numbers ════════════════════════════════════════════════════════ */

/* xoshiro256++ (Blackman & Vigna 2019) — 4 × 64-bit state, period 2^256 − 1. */
typedef struct { uint64_t s[4]; } rng_t;

static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static inline uint64_t rng_next(rng_t *r) {
    const uint64_t res = rotl(r->s[0] + r->s[3], 23) + r->s[0];
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];  r->s[3] ^= r->s[1];  r->s[1] ^= r->s[2];  r->s[0] ^= r->s[3];
    r->s[2] ^= t;        r->s[3] = rotl(r->s[3], 45);
    return res;
}

/* Seed the 256-bit state from one 64-bit seed with splitmix64 (the recommended way). */
static void rng_seed(rng_t *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
    }
}

/* Uniform on the OPEN interval (0, 1): 53 random bits, shifted by half a step,
 * so log(u) and 1/u are always finite. */
static inline double runif(rng_t *r) { return ((double)(rng_next(r) >> 11) + 0.5) * 0x1.0p-53; }

/* Uniform integer 0 .. n-1 (Lemire's multiply-shift; bias < n / 2^64, negligible). */
static inline int64_t runif_int(rng_t *r, int64_t n) {
    return (int64_t)(((__uint128_t)rng_next(r) * (uint64_t)n) >> 64);
}

/* log(k!) — a table for small k, Stirling's series above (error < 1e-13). */
static double LOGFACT[256];
static double INV[1024];        /* INV[x] = 1/x: lets the Poisson inversion multiply, not divide */
static int    logfact_ready = 0;
static void logfact_init(void) {
    if (logfact_ready) return;
    double s = 0.0;  LOGFACT[0] = 0.0;  INV[0] = 0.0;
    for (int k = 1; k < 256; k++) { s += log((double)k); LOGFACT[k] = s; }
    for (int k = 1; k < 1024; k++) INV[k] = 1.0 / (double)k;
    logfact_ready = 1;          /* benign race: every thread writes the same values */
}
static inline double logfact(int64_t k) {
    if (k < 256) return LOGFACT[k];
    const double x = (double)k + 1.0;
    return (x - 0.5) * log(x) - x + 0.91893853320467274178 + 1.0 / (12.0 * x) - 1.0 / (360.0 * x * x * x);
}

/* Poisson(mu).  Small mu: inversion (expected mu + 1 steps, exact).  Large mu:
 * Hörmann (1993) "The transformed rejection method for generating Poisson
 * random variables", algorithm PTRS (exact, ~1.2 uniforms per draw). */
static int64_t rpois(rng_t *r, double mu) {
    if (!(mu > 0.0)) return 0;
    if (mu < 12.0) {
        double p = exp(-mu), F = p, u = runif(r);
        int64_t x = 0;
        /* Walk up the cumulative distribution F(x) until it passes u.
         * p(x) = p(x-1) · mu / x, using the table INV[x] = 1/x (a division
         * costs ~10× a multiplication and sits on the critical path). */
        while (u > F && x < 1000) { x++; p *= mu * INV[x]; F += p; }
        return x;
    }
    const double slam = sqrt(mu), loglam = log(mu);
    const double b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
    const double invalpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2.0);
    for (;;) {
        const double U = runif(r) - 0.5, V = runif(r), us = 0.5 - fabs(U);
        const double kd = floor((2.0 * a / us + b) * U + mu + 0.43);
        if (us >= 0.07 && V <= vr) return (int64_t)kd;
        if (kd < 0.0 || (us < 0.013 && V > us)) continue;
        if (log(V) + log(invalpha) - log(a / (us * us) + b) <= -mu + kd * loglam - logfact((int64_t)kd))
            return (int64_t)kd;
    }
}

/* Binomial(n, p).  Small n·p: inversion; otherwise Hörmann's BTRS (exact). */
static int64_t rbinom(rng_t *r, int64_t n, double p) {
    if (n <= 0 || !(p > 0.0)) return 0;
    if (p >= 1.0) return n;
    if (p > 0.5) return n - rbinom(r, n, 1.0 - p);
    const double q = 1.0 - p;
    if ((double)n * p < 30.0) {
        const double s = p / q, a = (double)(n + 1) * s;
        double rr = pow(q, (double)n), u = runif(r);
        int64_t x = 0;
        while (u > rr && x < n) { u -= rr; x++; rr *= (a / (double)x - s); }
        return x;
    }
    const double spq = sqrt((double)n * p * q);
    const double b = 1.15 + 2.53 * spq, a = -0.0873 + 0.0248 * b + 0.01 * p;
    const double c = (double)n * p + 0.5, alpha = (2.83 + 5.1 / b) * spq, vr = 0.92 - 4.2 / b;
    const int64_t m = (int64_t)floor((double)(n + 1) * p);
    const double lpq = log(p / q), h = logfact(m) + logfact(n - m);
    for (;;) {
        const double U = runif(r) - 0.5, us = 0.5 - fabs(U);
        double V = runif(r);
        const double kd = floor((2.0 * a / us + b) * U + c);
        if (kd < 0.0 || kd > (double)n) continue;
        const int64_t k = (int64_t)kd;
        if (us >= 0.07 && V <= vr) return k;
        V = log(V * alpha / (a / (us * us) + b));
        if (V <= h - logfact(k) - logfact(n - k) + (double)(k - m) * lpq) return k;
    }
}

/* Walker/Vose alias table: draw category i with probability w[i] in O(1).
 * Build cost O(n); one uniform integer + one uniform per draw. */
typedef struct { int32_t n; double *prob; int32_t *alias; } alias_t;

static int alias_build(alias_t *t, const double *w, int32_t n) {
    t->n = n;
    t->prob  = (double *) malloc(sizeof(double)  * (size_t)(n > 0 ? n : 1));
    t->alias = (int32_t *)malloc(sizeof(int32_t) * (size_t)(n > 0 ? n : 1));
    double  *sc  = (double *) malloc(sizeof(double)  * (size_t)(n > 0 ? n : 1));
    int32_t *stk = (int32_t *)malloc(sizeof(int32_t) * (size_t)(2 * (n > 0 ? n : 1)));
    if (!t->prob || !t->alias || !sc || !stk) { free(sc); free(stk); return 0; }
    double tot = 0.0;
    for (int32_t i = 0; i < n; i++) tot += (w[i] > 0.0 ? w[i] : 0.0);
    int32_t *small = stk, *large = stk + n, ns = 0, nl = 0;
    for (int32_t i = 0; i < n; i++) {
        sc[i] = (tot > 0.0 ? (w[i] > 0.0 ? w[i] : 0.0) * n / tot : 1.0);
        if (sc[i] < 1.0) small[ns++] = i; else large[nl++] = i;
    }
    while (ns > 0 && nl > 0) {
        const int32_t s = small[--ns], l = large[--nl];
        t->prob[s] = sc[s];  t->alias[s] = l;
        sc[l] = (sc[l] + sc[s]) - 1.0;
        if (sc[l] < 1.0) small[ns++] = l; else large[nl++] = l;
    }
    while (nl > 0) { const int32_t l = large[--nl]; t->prob[l] = 1.0; t->alias[l] = l; }
    while (ns > 0) { const int32_t s = small[--ns]; t->prob[s] = 1.0; t->alias[s] = s; }
    free(sc);  free(stk);
    return 1;
}
static inline int32_t alias_draw(const alias_t *t, rng_t *r) {
    /* One 64-bit number does both jobs: the high 32 bits pick the column
     * (multiply-shift), the low 32 bits are the uniform for the coin flip. */
    const uint64_t x = rng_next(r);
    const int32_t i = (int32_t)(((x >> 32) * (uint64_t)t->n) >> 32);
    return (double)(x & 0xffffffffULL) * 0x1.0p-32 < t->prob[i] ? i : t->alias[i];
}
static void alias_free(alias_t *t) { free(t->prob); free(t->alias); t->prob = NULL; t->alias = NULL; }

/* ═══ Vectorisable exp / log ═══════════════════════════════════════════════
 * libm's exp() and log() are function calls the compiler cannot vectorise
 * (without -ffast-math, which would also break the NaN/Inf checks this file
 * relies on).  These versions are plain arithmetic, so a loop over a block of
 * bacteria compiles to SIMD instructions (2 doubles per instruction on ARM
 * NEON / SSE2, 4 with AVX2).  Accuracy: relative error < 1e-15 (a few ulp),
 * far below anything that matters for the simulation.                      */
static inline double as_dbl(uint64_t b) { double d; memcpy(&d, &b, 8); return d; }
static inline uint64_t as_u64(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }

/* exp(x) for x in [-708, 708]: x = n·ln2 + r, |r| <= ln2/2, e^r by a degree-13
 * Taylor polynomial (Horner), 2^n built directly in the exponent bits. */
static inline double fexp(double x) {
    x = x < -708.0 ? -708.0 : (x > 708.0 ? 708.0 : x);
    const double magic = 6755399441055744.0;                 /* 1.5·2^52: round-to-integer trick */
    const double nf = (x * 1.4426950408889634 + magic) - magic;
    const double r  = (x - nf * 6.93147180369123816490e-01) - nf * 1.90821492927058770002e-10;
    double p = 1.0 / 6227020800.0;                           /* 1/13! */
    p = p * r + 1.0 / 479001600.0;  p = p * r + 1.0 / 39916800.0;  p = p * r + 1.0 / 3628800.0;
    p = p * r + 1.0 / 362880.0;     p = p * r + 1.0 / 40320.0;     p = p * r + 1.0 / 5040.0;
    p = p * r + 1.0 / 720.0;        p = p * r + 1.0 / 120.0;       p = p * r + 1.0 / 24.0;
    p = p * r + 1.0 / 6.0;          p = p * r + 0.5;               p = p * r + 1.0;
    p = p * r + 1.0;
    const uint64_t e = as_u64(nf + (magic + 1023.0)) << 52;  /* bits of 2^n */
    return p * as_dbl(e);
}

/* log(x) for a positive normal x: x = 2^e·m with m in [√½, √2),
 * log m = 2·atanh(s), s = (m−1)/(m+1), |s| <= 0.1716, series to s^19. */
static inline double flog(double x) {
    const uint64_t b = as_u64(x);
    double e = as_dbl((b >> 52) | 0x4330000000000000ULL) - 4503599627370496.0 - 1023.0;
    double m = as_dbl((b & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL);
    const int big = m > 1.4142135623730951;
    m = big ? 0.5 * m : m;  e = big ? e + 1.0 : e;
    const double s = (m - 1.0) / (m + 1.0), z = s * s;
    double q = 1.0 / 19.0;
    q = q * z + 1.0 / 17.0;  q = q * z + 1.0 / 15.0;  q = q * z + 1.0 / 13.0;  q = q * z + 1.0 / 11.0;
    q = q * z + 1.0 / 9.0;   q = q * z + 1.0 / 7.0;   q = q * z + 1.0 / 5.0;   q = q * z + 1.0 / 3.0;
    q = q * z + 1.0;
    return e * 0.69314718055994530942 + 2.0 * s * q;
}

/* ═══ Small exported helpers ════════════════════════════════════════════════ */

int32_t nfds_n_theta(int32_t nD, int32_t nV) { return 8 + nD * (nD - 1) + nV; }

/* Smallest x with P(Poisson(2) <= x) >= q  (= R qpois(q, 2)); capped at 200. */
double nfds_lambda_c(double q) {
    if (!(q > 0.0)) return 0.0;
    double p = exp(-2.0), F = p;
    int x = 0;
    while (F < q * (1.0 - 64.0 * 2.220446049250313e-16) && x < 200) { x++; p *= 2.0 / x; F += p; }
    return (double)x;
}

/* Jensen–Shannon divergence (natural log) of two count vectors, each first
 * normalised to proportions.  NaN when either vector sums to 0 (= R jsd). */
double nfds_jsd(const double *p, const double *q, int32_t n) {
    double ps = 0.0, qs = 0.0, s = 0.0;
    for (int32_t i = 0; i < n; i++) { ps += p[i]; qs += q[i]; }
    if (!(ps > 0.0) || !(qs > 0.0)) return NAN;
    for (int32_t i = 0; i < n; i++) {
        const double pi = p[i] / ps, qi = q[i] / qs, m = 0.5 * (pi + qi);
        if (m > 0.0 && pi > 0.0) s += 0.5 * pi * log(pi / m);
        if (m > 0.0 && qi > 0.0) s += 0.5 * qi * log(qi / m);
    }
    return s;
}

void nfds_record_free(nfds_record *rec) {
    if (!rec) return;
    free(rec->h_id); free(rec->h_geno); free(rec->h_deme); free(rec->h_age);
    free(rec->h_tinf); free(rec->h_tclr); free(rec->h_ncoinf); free(rec->h_imm);
    free(rec->f_id); free(rec->f_geno); free(rec->f_deme); free(rec->f_ncoinf);
    free(rec->f_nstr); free(rec->f_cap); free(rec->blocked);
    rec->h_id = NULL; rec->h_geno = rec->h_deme = rec->h_tinf = rec->h_tclr = NULL;
    rec->h_ncoinf = rec->h_imm = NULL; rec->h_age = NULL;
    rec->f_id = NULL; rec->f_geno = rec->f_deme = rec->f_ncoinf = rec->f_nstr = rec->f_cap = NULL;
    rec->blocked = NULL; rec->nh = rec->nf = 0; rec->nmonth = 0;
}

/* ═══ Work space for one run ════════════════════════════════════════════════ */
/* "b_" = per bacterium, "h_" = per host of the CURRENT month, "nh_" = hosts
 * being created for the NEXT month (swapped at the end of each month). */
typedef struct {
    int64_t max_n;                       /* capacity: floor(10k) + round(k) + 1      */
    int32_t *b_gen, *b_host;             /* genotype and host of each bacterium       */
    int32_t *nb_gen, *nb_host;           /* the same for the next generation          */
    int32_t *off;                        /* offspring drawn per bacterium             */
    int32_t *list;                       /* scratch list of bacterium/parent indices  */
    int32_t *h_deme, *h_cap, *h_nstr, *h_head, *h_nbac;   /* current hosts           */
    int64_t *h_id;                       /* host ID (counts up over the whole run)    */
    double  *h_age;
    int32_t *nh_deme, *nh_cap, *nh_nstr, *nh_head;        /* next-month hosts         */
    int64_t *nh_id;
    int32_t *nd_gen, *nd_next;           /* strain lists: node pool (gen, next node)  */
    int32_t *dh_list;                    /* next-month hosts grouped by deme          */
    /* fixed-size tables                                                         */
    double *cnt, *nPer, *freq, *fitK, *sEl, *lVs, *mW, *mWrow, *simf;
    double *eb_u, *eb_u2, *eb_mu, *eb_em;  /* block buffers for step E (EB each)    */
    int32_t *gl_off, *gl_loc;  double *gl_val;            /* sparse G0 per genotype    */
    int32_t *vt_pat, npat;               /* VT profile (bitmask) per genotype          */
    int32_t *h_cmask;                    /* per host: bitmask of vaccines covering it   */
    double  *vtab;                       /* [d][cmask][profile] vaccine factor           */
    alias_t *age_tab, *imm_tab, deme_tab;
    int32_t *dh_start, *dh_cnt, *d_off, *d_cnt;
} ws_t;

static void ws_free(ws_t *w, int32_t nD) {
    void *ptrs[] = { w->b_gen, w->b_host, w->nb_gen, w->nb_host, w->off, w->list,
                     w->h_deme, w->h_cap, w->h_nstr, w->h_head, w->h_nbac, w->h_id, w->h_cmask, w->vtab,
                     w->h_age, w->nh_deme, w->nh_cap, w->nh_nstr, w->nh_head, w->nh_id,
                     w->nd_gen, w->nd_next, w->dh_list, w->cnt, w->nPer, w->freq, w->fitK,
                     w->sEl, w->lVs, w->mW, w->mWrow, w->simf, w->eb_u, w->eb_u2, w->eb_mu, w->eb_em, w->gl_off, w->gl_loc, w->gl_val, w->vt_pat,
                     w->dh_start, w->dh_cnt, w->d_off, w->d_cnt };
    for (size_t i = 0; i < sizeof(ptrs) / sizeof(ptrs[0]); i++) free(ptrs[i]);
    if (w->age_tab) { for (int32_t d = 0; d < nD; d++) alias_free(&w->age_tab[d]); free(w->age_tab); }
    if (w->imm_tab) { for (int32_t d = 0; d < nD; d++) alias_free(&w->imm_tab[d]); free(w->imm_tab); }
    alias_free(&w->deme_tab);
}

#define ALLOC(ptr, type, n) do { (ptr) = (type *)malloc(sizeof(type) * (size_t)((n) > 0 ? (n) : 1)); \
                                 if (!(ptr)) return 0; } while (0)

static int ws_alloc(ws_t *w, const nfds_data *D) {
    memset(w, 0, sizeof(*w));
    const int32_t nG = D->nG, nL = D->nL, nD = D->nD, nV = D->nV;
    /* Capacity: a month whose offspring total reaches 10·k is rejected (popRunaway),
     * and immigration then adds at most round(k): the population never exceeds 11·k.
     * The starting population (Σ n_init) must fit too — it normally is ≤ k, but
     * the deme capacities kD can be changed independently of k (e.g. in tests). */
    int64_t n0 = 0;
    for (int32_t d = 0; d < D->nD; d++) n0 += D->n_init[d];
    w->max_n = (int64_t)floor(10.0 * D->k) + (int64_t)llround(D->k) + 1;
    if (n0 + (int64_t)llround(D->k) + 1 > w->max_n) w->max_n = n0 + (int64_t)llround(D->k) + 1;
    const int64_t N = w->max_n;
    w->npat = (nV <= 6) ? (1 << nV) : 0;      /* VT profiles as bitmasks (nV ≤ 6)    */
    ALLOC(w->b_gen, int32_t, N);  ALLOC(w->b_host, int32_t, N);
    ALLOC(w->nb_gen, int32_t, N); ALLOC(w->nb_host, int32_t, N);
    ALLOC(w->off, int32_t, N);    ALLOC(w->list, int32_t, N);
    ALLOC(w->h_deme, int32_t, N); ALLOC(w->h_cap, int32_t, N); ALLOC(w->h_nstr, int32_t, N);
    ALLOC(w->h_head, int32_t, N); ALLOC(w->h_nbac, int32_t, N); ALLOC(w->h_id, int64_t, N);
    ALLOC(w->h_cmask, int32_t, N);  ALLOC(w->h_age, double, N);
    ALLOC(w->vtab, double, (int64_t)nD * (w->npat > 0 ? w->npat : 1) * (w->npat > 0 ? w->npat : 1));
    ALLOC(w->nh_deme, int32_t, N); ALLOC(w->nh_cap, int32_t, N); ALLOC(w->nh_nstr, int32_t, N);
    ALLOC(w->nh_head, int32_t, N); ALLOC(w->nh_id, int64_t, N);
    ALLOC(w->nd_gen, int32_t, N);  ALLOC(w->nd_next, int32_t, N);  ALLOC(w->dh_list, int32_t, N);
    ALLOC(w->cnt, double, (int64_t)nG * nD);  ALLOC(w->nPer, double, nD);
    ALLOC(w->freq, double, (int64_t)nL * nD); ALLOC(w->fitK, double, (int64_t)nG * nD);
    ALLOC(w->sEl, double, nL);  ALLOC(w->lVs, double, nV);
    ALLOC(w->mW, double, (int64_t)nD * nD);   ALLOC(w->mWrow, double, nD);
    ALLOC(w->simf, double, (int64_t)D->nC * nD);
    ALLOC(w->eb_u, double, EB);  ALLOC(w->eb_u2, double, EB);  ALLOC(w->eb_mu, double, EB);  ALLOC(w->eb_em, double, EB);
    ALLOC(w->dh_start, int32_t, nD + 1); ALLOC(w->dh_cnt, int32_t, nD);
    ALLOC(w->d_off, int32_t, nD + 1);    ALLOC(w->d_cnt, int32_t, nD);
    ALLOC(w->vt_pat, int32_t, nG);

    /* Sparse genes per genotype: gene l of genotype g is stored only if G0 != 0. */
    int64_t nnz = 0;
    for (int64_t i = 0; i < (int64_t)nG * nL; i++) nnz += (D->G0[i] != 0.0);
    ALLOC(w->gl_off, int32_t, nG + 1);  ALLOC(w->gl_loc, int32_t, nnz);  ALLOC(w->gl_val, double, nnz);
    int64_t z = 0;
    for (int32_t g = 0; g < nG; g++) {
        w->gl_off[g] = (int32_t)z;
        for (int32_t l = 0; l < nL; l++) {
            const double v = D->G0[g + (int64_t)nG * l];
            if (v != 0.0) { w->gl_loc[z] = l; w->gl_val[z] = v; z++; }
        }
    }
    w->gl_off[nG] = (int32_t)z;

    /* VT profile of each genotype as a bitmask (bit v = targeted by vaccine v). */
    for (int32_t g = 0; g < nG; g++) {
        int32_t m = 0;
        for (int32_t v = 0; v < nV && v < 31; v++) if (D->VT[g + (int64_t)nG * v] != 0.0) m |= (1 << v);
        w->vt_pat[g] = m;
    }

    /* Alias tables: host age per deme, immigrant genotype per deme, immigrant deme. */
    w->age_tab = (alias_t *)calloc((size_t)nD, sizeof(alias_t));
    w->imm_tab = (alias_t *)calloc((size_t)nD, sizeof(alias_t));
    if (!w->age_tab || !w->imm_tab) return 0;
    for (int32_t d = 0; d < nD; d++) {
        if (!alias_build(&w->age_tab[d], D->a_prob + (int64_t)D->nA * d, D->nA)) return 0;
        if (!alias_build(&w->imm_tab[d], D->mP0 + (int64_t)nG * d, nG)) return 0;
    }
    if (!alias_build(&w->deme_tab, D->dProp, nD)) return 0;
    return 1;
}

/* ═══ The simulation ════════════════════════════════════════════════════════ */

/* ── Strain ceiling, revealed lazily ─────────────────────────────────────────
 * Each host's ceiling is C = 1 + floor(X), X ~ Exponential(mean λ_c), so
 *     P(C ≥ c + 1 | C ≥ c) = P(X ≥ c | X ≥ c − 1) = e^(−1/λ_c) =: ρ   for every c,
 * because the exponential is memoryless.  So the ceiling never has to be drawn
 * up front: when a NEW strain arrives at a host holding c strains whose
 * ceiling has not been reached yet (h_cap == 0 = "unknown, ≥ c"), it is
 * accepted with probability ρ; at the first refusal the ceiling is fixed at
 * c (h_cap = c) and every later new strain is blocked.  This gives each host
 * exactly the distribution above, with one uniform per arrival and no log().
 * For the output table, a ceiling still unknown at the end is completed as
 * c + floor(Exponential(mean λ_c)) (memorylessness again). */
static inline int accept_strain(rng_t *r, int32_t *cap, int32_t nstr, double rho) {
    if (*cap > 0) return nstr < *cap;              /* ceiling already known            */
    if (runif(r) < rho) return 1;                  /* C ≥ nstr + 1: room for one more  */
    *cap = nstr;                                   /* refused: the ceiling is nstr     */
    return 0;
}
static inline int32_t draw_excess(rng_t *r, double lambda_c) {
    if (!(lambda_c > 0.0)) return 0;
    const double x = -lambda_c * log(runif(r));
    return x < 1e6 ? (int32_t)x : 1000000;
}

int32_t nfds_simulate(const nfds_data *D, const double *theta, int32_t ntheta,
                      uint64_t seed, int32_t *result, const double *obs, double eps,
                      double *dist, nfds_record *rec) {
    const int32_t nG = D->nG, nD = D->nD, nV = D->nV, nC = D->nC, nT = D->nT, nL = D->nL;
    const int64_t nR = (int64_t)nC * nD;
    const double  worst = (double)nT * log(2.0);
    if (dist) *dist = worst;
    if (ntheta != nfds_n_theta(nD, nV)) return NFDS_EBADTHETA;
    logfact_init();

    /* ── Parameters: prior units -> model units [= R m.nfds "Parameter transformation"] ── */
    const double prop_strong = theta[0];
    const double f_sel       = theta[1];
    const double w_sel       = theta[2];
    const double migration   = theta[3] * 0.2;          /* immigration per month, 0–0.2   */
    const double co_inf      = theta[4];
    const double alpha       = theta[5];                /* Pareto shape (> 1)             */
    const double x_m         = theta[6];                /* immunity clearance probability */
    const double lambda_c    = nfds_lambda_c(theta[7]); /* mean strain-ceiling excess     */
    if (!(alpha > 1.0) || !(x_m >= 0.0 && x_m <= 1.0) || !(co_inf >= 0.0)) return NFDS_EBADPAR;
    const double p_land = co_inf / (1.0 + co_inf);       /* burst lands in an occupied host */
    const double rho = lambda_c > 0.0 ? exp(-1.0 / lambda_c) : 0.0;   /* P(room for one more strain) */
    /* Pareto with mean 1: scale x_min = (α−1)/α; α = ∞ (or huge) means W ≡ 1. */
    const int    use_pareto = isfinite(alpha) && alpha < 1e8;
    const double par_xmin = (alpha - 1.0) / alpha, par_inv = 1.0 / alpha;
    const double inv_keep = x_m < 1.0 ? 1.0 / (1.0 - x_m) : 0.0;   /* rescales u after the x_m test */

    ws_t W_;  ws_t *w = &W_;
    if (!ws_alloc(w, D)) { ws_free(w, nD); return NFDS_ENOMEM; }

    int32_t ret = NFDS_OK;
    rng_t R_;  rng_t *rg = &R_;  rng_seed(rg, seed);

    /* Host travel matrix mW[d1 + nD*d2] (×0.1) and total leaving rate per deme. */
    int32_t pi = 8;
    for (int32_t i = 0; i < nD * nD; i++) w->mW[i] = 0.0;
    for (int32_t d1 = 0; d1 < nD; d1++) for (int32_t d2 = 0; d2 < nD; d2++) {
        if (d1 == d2) continue;
        w->mW[d1 + nD * d2] = theta[pi++] * 0.1;
    }
    int any_mw = 0;
    for (int32_t d1 = 0; d1 < nD; d1++) {
        double s = 0.0;
        for (int32_t d2 = 0; d2 < nD; d2++) s += w->mW[d1 + nD * d2];
        w->mWrow[d1] = s;  any_mw |= (s > 0.0);
        if (!(s < 1.0 + 1e-9)) { ws_free(w, nD); return NFDS_EBADMW; }   /* [= R stopifnot(rowSums < 1)] */
    }
    for (int32_t v = 0; v < nV; v++) w->lVs[v] = log1p(-theta[pi++] * 0.5);   /* log(1 − efficacy) */
    /* Vaccine-factor table: vtab[d][cov mask][VT profile] = exp(Σ_{v in both} u_vd·log(1−vSel_v)). */
    if (w->npat > 0) {
        const int32_t P = w->npat;
        for (int32_t d = 0; d < nD; d++) for (int32_t cm = 0; cm < P; cm++) for (int32_t pt = 0; pt < P; pt++) {
            double s = 0.0;
            for (int32_t v = 0; v < nV; v++) if ((cm & pt) & (1 << v)) s += D->u_pt[v + (int64_t)nV * d] * w->lVs[v];
            w->vtab[((int64_t)d * P + cm) * P + pt] = exp(s);
        }
    }

    /* Per-locus NFDS weights: weak everywhere, strong on the first floor(L·propStrong)
     * genes of sel_rank (smallest deviation statistic first) [= R sEl]. */
    for (int32_t l = 0; l < nL; l++) w->sEl[l] = log1p(w_sel);
    const int32_t n_strong = (int32_t)floor((double)nL * prop_strong);
    for (int32_t j = 0; j < n_strong && j < nL; j++) w->sEl[D->sel_rank[j]] = log1p(f_sel);

    const double  pop_runaway = 10.0 * D->k;              /* [= R popRunaway]   */
    const int64_t k_round = (int64_t)llround(D->k);
    const int32_t nmonth = D->n_gen - D->t_min;

    /* Record buffers (only when asked for). */
    int64_t hcap = 0;
    if (rec) {
        nfds_record_free(rec);
        hcap = rec->max_hist * (int64_t)(nmonth > 0 ? nmonth : 1);
        rec->h_id = malloc(sizeof(int64_t) * (size_t)(hcap + 1));
        rec->h_geno = malloc(sizeof(int32_t) * (size_t)(hcap + 1)); rec->h_deme = malloc(sizeof(int32_t) * (size_t)(hcap + 1));
        rec->h_age = malloc(sizeof(double) * (size_t)(hcap + 1));   rec->h_tinf = malloc(sizeof(int32_t) * (size_t)(hcap + 1));
        rec->h_tclr = malloc(sizeof(int32_t) * (size_t)(hcap + 1)); rec->h_ncoinf = malloc(sizeof(int32_t) * (size_t)(hcap + 1));
        rec->h_imm = malloc(sizeof(int32_t) * (size_t)(hcap + 1));
        rec->nmonth = nmonth;  rec->blocked = calloc((size_t)(nmonth > 0 ? nmonth : 1), sizeof(int64_t));
        if (!rec->h_id || !rec->h_geno || !rec->h_deme || !rec->h_age || !rec->h_tinf ||
            !rec->h_tclr || !rec->h_ncoinf || !rec->h_imm || !rec->blocked) { ws_free(w, nD); return NFDS_ENOMEM; }
    }

    /* ── Initial population [= R "Initial population"]: n_init[d] bacteria per deme,
     *    each a random pre-vaccine isolate of that deme, each in its own host. ── */
    int64_t n = 0, n_host = 0, h_ctr = 0;
    for (int32_t d = 0; d < nD; d++) {
        const int32_t a = D->pre_off[d], m = D->pre_off[d + 1] - a;
        for (int32_t j = 0; j < D->n_init[d]; j++) {
            w->b_gen[n] = D->pre_gen[a + (int32_t)runif_int(rg, m)];
            w->b_host[n] = (int32_t)n_host;
            w->h_deme[n_host] = d;  w->h_cap[n_host] = 0;
            w->h_nstr[n_host] = 1;  w->h_id[n_host] = ++h_ctr;
            n++;  n_host++;
        }
    }
    int32_t t_inf = D->t_min;                             /* month current infections began */
    for (int64_t i = 0; i < nR * nT; i++) result[i] = 0;
    int32_t t_ptr = 0;
    double  dsum = 0.0;
    const int32_t npat = w->npat;

    /* ═══ Main loop: one iteration per month ═══════════════════════════════ */
    for (int32_t t = D->t_min + 1; t <= D->n_gen; t++) {
        const int32_t mi = t - D->t_min - 1;              /* 0-based month index        */

        /* ── A. Genotype counts per deme ─────────────────────────────────── */
        memset(w->cnt, 0, sizeof(double) * (size_t)nG * nD);
        memset(w->nPer, 0, sizeof(double) * (size_t)nD);
        for (int64_t i = 0; i < n; i++) {
            const int32_t d = w->h_deme[w->b_host[i]];
            w->cnt[w->b_gen[i] + (int64_t)nG * d] += 1.0;  w->nPer[d] += 1.0;
        }
        for (int32_t d = 0; d < nD; d++) if (w->nPer[d] < 1.0) { ret = NFDS_FAIL; goto done; }

        /* ── B. ★ NFDS fitness, folded together with (1 − m)·K_d/N_d ─────────
         *  freq[l,d] = Σ_g n_gd·G_gl / N_d               (current gene frequency)
         *  adj [l,d] = (e_ld − freq[l,d]) · s_l          (reused in-place in freq)
         *  fitK[g,d] = exp(Σ_l G_gl·adj[l,d]) · (1 − m) · K_d / N_d                */
        memset(w->freq, 0, sizeof(double) * (size_t)nL * nD);
        for (int32_t d = 0; d < nD; d++) {
            double *fr = w->freq + (int64_t)nL * d;
            for (int32_t g = 0; g < nG; g++) {
                const double c = w->cnt[g + (int64_t)nG * d];
                if (c == 0.0) continue;
                for (int32_t z = w->gl_off[g]; z < w->gl_off[g + 1]; z++) fr[w->gl_loc[z]] += c * w->gl_val[z];
            }
            const double inv = 1.0 / w->nPer[d];
            const double *e = D->eqm_pre + (int64_t)nL * d;
            for (int32_t l = 0; l < nL; l++) fr[l] = (e[l] - fr[l] * inv) * w->sEl[l];
        }
        for (int32_t d = 0; d < nD; d++) {
            const double *adj = w->freq + (int64_t)nL * d;
            const double dens = (1.0 - migration) * D->kD[d] / w->nPer[d];
            for (int32_t g = 0; g < nG; g++) {
                if (w->cnt[g + (int64_t)nG * d] == 0.0) continue;   /* only genotypes present in d */
                double s = 0.0;
                for (int32_t z = w->gl_off[g]; z < w->gl_off[g + 1]; z++) s += w->gl_val[z] * adj[w->gl_loc[z]];
                w->fitK[g + (int64_t)nG * d] = exp(s) * dens;
            }
        }

        /* ── C–D. Host age and vaccine coverage, once per HOST ─────────────────
         *  A host of age a in deme d is covered by vaccine v when the vaccine has
         *  started and the host was younger than the age window when it did:
         *      t ≥ start_vd  and  a − (t − start_vd) < window_vd   [= R cOv]
         *  Store the set of covering vaccines as a bitmask; the vaccine factor
         *      V = exp(Σ_v u_vd · covered_v · VT_gv · log(1 − vSel_v))
         *  then depends only on (deme, coverage mask, genotype's VT profile) and
         *  is read from the table vtab built once per run (no exp per host). */
        for (int64_t h = 0; h < n_host; h++) {
            const int32_t d = w->h_deme[h];
            const double age = D->a_lev[alias_draw(&w->age_tab[d], rg)];
            w->h_age[h] = age;
            int32_t m = 0;
            for (int32_t v = 0; v < nV && v < 31; v++) {
                const double sv = D->vstart[v + (int64_t)nV * d];
                if ((t >= sv) && (age - (t - sv) < D->a_coh[v + (int64_t)nV * d])) m |= (1 << v);
            }
            w->h_cmask[h] = m;
        }

        /* Optional mean standardisation [= R meanStandardize]: divide every λ by the
         * mean of F·V·(1 − m) over all bacteria (one extra pass). */
        double mean_scale = 1.0;
        if (D->mean_std) {
            double s = 0.0;
            for (int64_t i = 0; i < n; i++) {
                const int32_t hh = w->b_host[i], d = w->h_deme[hh], g = w->b_gen[i];
                const double vf = npat > 0 ? w->vtab[((int64_t)d * npat + w->h_cmask[hh]) * npat + w->vt_pat[g]] : 1.0;
                s += w->fitK[g + (int64_t)nG * d] / (D->kD[d] / w->nPer[d]) * vf;
            }
            mean_scale = (double)n / s;
        }

        /* ── E. Offspring: immunity clearance (x_m), then Poisson(λ·W), W ~ Pareto ──
         *  Done in blocks of EB bacteria, in three passes, so that the expensive
         *  maths (log, exp) runs as SIMD over the whole block:
         *    pass 1 (scalar)  random numbers, immunity test, λ from the tables
         *    pass 2 (SIMD)    W = x_min·u^(−1/α);  μ = λ·W;  e^(−μ)
         *    pass 3 (scalar)  Poisson(μ) by inversion from e^(−μ) (PTRS if μ ≥ 12) */
        int64_t total = 0;
        for (int64_t i0 = 0; i0 < n; i0 += EB) {
            const int32_t nb = (int32_t)(n - i0 < EB ? n - i0 : EB);
            double *bu = w->eb_u, *bu2 = w->eb_u2, *bmu = w->eb_mu, *bem = w->eb_em;
            /* pass 1: one uniform u serves two draws — u < x_m means "cleared by
             * immunity"; otherwise (u − x_m)/(1 − x_m) is again uniform on (0, 1)
             * and becomes the Pareto draw.  u2 drives the Poisson inversion. */
            for (int32_t j = 0; j < nb; j++) {
                const int64_t i = i0 + j;
                const int32_t hh = w->b_host[i], d = w->h_deme[hh], g = w->b_gen[i];
                const double u = runif(rg);
                if (u < x_m) { w->off[i] = -1; bu[j] = 0.5; bmu[j] = 0.0; bu2[j] = 0.0; continue; }
                w->off[i] = 0;
                bu[j] = (u - x_m) * inv_keep;
                bu2[j] = runif(rg);
                double vf;
                if (npat > 0) vf = w->vtab[((int64_t)d * npat + w->h_cmask[hh]) * npat + w->vt_pat[g]];
                else {                                               /* rare path: > 6 vaccines */
                    double sv2 = 0.0;  const double age = w->h_age[hh];
                    for (int32_t v = 0; v < nV; v++) {
                        const double sv = D->vstart[v + (int64_t)nV * d];
                        if ((t >= sv) && (age - (t - sv) < D->a_coh[v + (int64_t)nV * d]))
                            sv2 += D->u_pt[v + (int64_t)nV * d] * D->VT[g + (int64_t)nG * v] * w->lVs[v];
                    }
                    vf = exp(sv2);
                }
                /* λ_i = F_gd·(1−m)·K_d/N_d (fitK) × vaccine factor (× mean scale) */
                bmu[j] = w->fitK[g + (int64_t)nG * d] * vf * mean_scale;
            }
            /* pass 2 (SIMD): Pareto weight and e^(−μ) */
            if (use_pareto)
                for (int32_t j = 0; j < nb; j++) bmu[j] *= par_xmin * fexp(-flog(bu[j]) * par_inv);
            for (int32_t j = 0; j < nb; j++) bem[j] = fexp(-bmu[j]);
            /* pass 3: Poisson draws */
            for (int32_t j = 0; j < nb; j++) {
                const int64_t i = i0 + j;
                if (w->off[i] < 0) continue;                         /* cleared by immunity */
                const double mu = bmu[j];
                if (!(mu < 1e15)) { ret = NFDS_FAIL; goto done; }    /* non-finite / absurd rate */
                int64_t o;
                if (mu < 12.0) {      /* inversion: walk up F(x) until it passes u2 */
                    double pk = bem[j], F = pk;  const double u2 = bu2[j];
                    o = 0;
                    while (u2 > F && o < 1000) { o++; pk *= mu * INV[o]; F += pk; }
                } else o = rpois(rg, mu);
                total += o;
                if ((double)total >= pop_runaway) { ret = NFDS_FAIL; goto done; }   /* [= R popRunaway] */
                w->off[i] = (int32_t)o;
            }
        }
        if (total < 1) { ret = NFDS_FAIL; goto done; }

        /* ── Infection history: cleared infections (no offspring), at most max_hist
         *    per month, a uniform random subset (reservoir sampling)  [= R hHist] ── */
        if (rec) {
            for (int64_t h = 0; h < n_host; h++) w->h_nbac[h] = 0;
            for (int64_t i = 0; i < n; i++) w->h_nbac[w->b_host[i]]++;
            int64_t seen = 0, kept = 0, base = rec->nh;
            for (int64_t i = 0; i < n; i++) {
                if (w->off[i] > 0) continue;
                seen++;
                int64_t slot;
                if (kept < rec->max_hist) slot = kept++;
                else { const int64_t r = runif_int(rg, seen); if (r >= rec->max_hist) continue; slot = r; }
                const int32_t hh = w->b_host[i];
                rec->h_id[base + slot] = w->h_id[hh];      rec->h_geno[base + slot] = w->b_gen[i];
                rec->h_deme[base + slot] = w->h_deme[hh];  rec->h_age[base + slot] = w->h_age[hh];
                rec->h_tinf[base + slot] = t_inf;          rec->h_tclr[base + slot] = t;
                rec->h_ncoinf[base + slot] = w->h_nbac[hh]; rec->h_imm[base + slot] = (w->off[i] < 0);
            }
            rec->nh += kept;
        }

        /* ── F. Next-generation hosts: bursts, co-infection and the strain ceiling ──
         *  1. List the parents (bacteria with offspring), grouped by deme.
         *  2. Visit them in random order (only needed when bursts can land in
         *     occupied hosts, i.e. coInf > 0).
         *  3. Each burst: with probability p_land, and if the deme already has a
         *     host this month, pick one of those hosts at random:
         *        same strain already there        -> join
         *        fewer strains than the ceiling   -> join as a new strain
         *        ceiling reached                  -> BLOCKED, the burst is lost
         *     otherwise start a new host with its own ceiling C = 1 + floor(Exp(λ_c)). */
        for (int32_t d = 0; d <= nD; d++) w->d_off[d] = 0;
        for (int64_t i = 0; i < n; i++) if (w->off[i] > 0) w->d_off[w->h_deme[w->b_host[i]] + 1]++;
        for (int32_t d = 0; d < nD; d++) { w->d_off[d + 1] += w->d_off[d]; w->d_cnt[d] = 0; }
        for (int64_t i = 0; i < n; i++) if (w->off[i] > 0) {
            const int32_t d = w->h_deme[w->b_host[i]];
            w->list[w->d_off[d] + w->d_cnt[d]++] = (int32_t)i;
        }
        for (int32_t d = 0; d < nD; d++) { w->dh_start[d] = w->d_off[d]; w->dh_cnt[d] = 0; }
        int64_t nn = 0, nh = 0, nnode = 0, blocked = 0;
        for (int32_t d = 0; d < nD; d++) {
            const int32_t a = w->d_off[d], m = w->d_off[d + 1] - a;
            int32_t *lst = w->list + a;
            if (p_land > 0.0)                                   /* Fisher–Yates shuffle */
                for (int32_t j = m - 1; j > 0; j--) {
                    const int32_t r = (int32_t)runif_int(rg, j + 1), tmp = lst[j];
                    lst[j] = lst[r];  lst[r] = tmp;
                }
            for (int32_t j = 0; j < m; j++) {
                const int32_t i = lst[j], g = w->b_gen[i], o = w->off[i];
                int32_t H = -1;
                if (p_land > 0.0 && w->dh_cnt[d] > 0 && runif(rg) < p_land) {
                    const int32_t cand = w->dh_list[w->dh_start[d] + (int32_t)runif_int(rg, w->dh_cnt[d])];
                    int has = 0;
                    for (int32_t z = w->nh_head[cand]; z >= 0; z = w->nd_next[z]) if (w->nd_gen[z] == g) { has = 1; break; }
                    if (has) H = cand;
                    else if (accept_strain(rg, &w->nh_cap[cand], w->nh_nstr[cand], rho)) {
                        w->nd_gen[nnode] = g;  w->nd_next[nnode] = w->nh_head[cand];  w->nh_head[cand] = (int32_t)nnode++;
                        w->nh_nstr[cand]++;  H = cand;
                    } else { blocked++; continue; }             /* strain ceiling reached */
                } else {                                        /* start a new host         */
                    H = (int32_t)nh++;
                    w->nh_deme[H] = d;  w->nh_cap[H] = 0;      /* 0 = ceiling not reached yet (see accept_strain) */
                    w->nh_nstr[H] = 1;  w->nh_id[H] = ++h_ctr;
                    w->nd_gen[nnode] = g;  w->nd_next[nnode] = -1;  w->nh_head[H] = (int32_t)nnode++;
                    w->dh_list[w->dh_start[d] + w->dh_cnt[d]++] = H;
                }
                for (int32_t q = 0; q < o; q++) { w->nb_gen[nn] = g;  w->nb_host[nn] = H;  nn++; }
            }
        }
        if (rec) rec->blocked[mi] = blocked;

        /* Swap: the new generation and its hosts become current. */
        { int32_t *tp;
          tp = w->b_gen;   w->b_gen   = w->nb_gen;   w->nb_gen   = tp;
          tp = w->b_host;  w->b_host  = w->nb_host;  w->nb_host  = tp;
          tp = w->h_deme;  w->h_deme  = w->nh_deme;  w->nh_deme  = tp;
          tp = w->h_cap;   w->h_cap   = w->nh_cap;   w->nh_cap   = tp;
          tp = w->h_nstr;  w->h_nstr  = w->nh_nstr;  w->nh_nstr  = tp;
          tp = w->h_head;  w->h_head  = w->nh_head;  w->nh_head  = tp;
          int64_t *ti = w->h_id;  w->h_id = w->nh_id;  w->nh_id = ti; }
        n = nn;  n_host = nh;  t_inf = t;

        /* ── G1. Host travel [= R mWithin]: each HOST independently leaves deme d
         *    with probability Σ_d2 mW[d, d2], to d2 with probability ∝ mW[d, d2].
         *    All bacteria in the host travel with it (a host is in ONE deme).   ── */
        if (nD > 1 && any_mw) {
            for (int64_t h = 0; h < n_host; h++) {
                const int32_t d = w->h_deme[h];
                const double pl = w->mWrow[d];
                if (!(pl > 0.0) || !(runif(rg) < pl)) continue;
                const double u = runif(rg) * pl;
                double acc = 0.0;  int32_t to = d;
                for (int32_t d2 = 0; d2 < nD; d2++) {
                    if (d2 == d) continue;
                    acc += w->mW[d + nD * d2];  to = d2;
                    if (u <= acc) break;
                }
                w->h_deme[h] = to;
            }
        }

        /* ── G2. Immigration [= R nMig ~ Binomial(round(k), min(1, m·k/n))]: each
         *    immigrant goes to a deme ∝ its size, has a genotype from that deme's
         *    SC-balanced pool, and a new host of its own.                     ── */
        if (migration > 0.0) {
            const double pm = migration * D->k / (double)(n > 0 ? n : 1);
            const int64_t n_mig = rbinom(rg, k_round, pm < 1.0 ? pm : 1.0);
            if (n + n_mig > w->max_n) { ret = NFDS_FAIL; goto done; }   /* cannot happen */
            for (int64_t j = 0; j < n_mig; j++) {
                const int32_t d = alias_draw(&w->deme_tab, rg);
                const int32_t g = alias_draw(&w->imm_tab[d], rg);
                w->b_gen[n] = g;  w->b_host[n] = (int32_t)n_host;
                w->h_deme[n_host] = d;  w->h_cap[n_host] = 0;
                w->h_nstr[n_host] = 1;  w->h_id[n_host] = ++h_ctr;
                w->nd_gen[nnode] = g;  w->nd_next[nnode] = -1;  w->h_head[n_host] = (int32_t)nnode++;
                n++;  n_host++;
            }
        }

        /* ── H. Survey month: draw nObs[t, d] bacteria per deme (with replacement)
         *    and count them by (deme, class)                         [= R rec.eQm] ── */
        if (t_ptr < nT && t == D->eqm_dates[t_ptr]) {
            for (int32_t d = 0; d <= nD; d++) w->d_off[d] = 0;
            for (int64_t i = 0; i < n; i++) w->d_off[w->h_deme[w->b_host[i]] + 1]++;
            for (int32_t d = 0; d < nD; d++) { w->d_off[d + 1] += w->d_off[d]; w->d_cnt[d] = 0; }
            for (int64_t i = 0; i < n; i++) {
                const int32_t d = w->h_deme[w->b_host[i]];
                w->list[w->d_off[d] + w->d_cnt[d]++] = (int32_t)i;
            }
            int32_t *col = result + nR * t_ptr;
            for (int32_t d = 0; d < nD; d++) {
                const int32_t ntd = D->nobs[t_ptr + nT * d];
                if (ntd == 0) continue;
                const int32_t a = w->d_off[d], m = w->d_off[d + 1] - a;
                if (m == 0) { ret = NFDS_FAIL; goto done; }      /* [= R if(!length(iD)) NULL] */
                for (int32_t j = 0; j < ntd; j++) {
                    const int32_t i = w->list[a + (int32_t)runif_int(rg, m)];
                    col[(int64_t)d * nC + D->class_idx[w->b_gen[i]]]++;
                }
            }
            /* Early stop: distances only add up, so once the running sum reaches
             * eps the ABC will reject this run whatever the later months give. */
            if (obs) {
                for (int64_t r = 0; r < nR; r++) w->simf[r] = (double)col[r];
                const double j = nfds_jsd(w->simf, obs + nR * t_ptr, (int32_t)nR);
                dsum += j;
                if (isfinite(eps) && isfinite(dsum) && dsum >= eps && t_ptr + 1 < nT) {
                    t_ptr++;  ret = NFDS_EARLY;  goto done;
                }
            }
            t_ptr++;
        }
    }   /* ═══ end of monthly loop ═══ */

    /* ── Final population snapshot [= R hostState] ─────────────────────────── */
    if (rec) {
        for (int64_t h = 0; h < n_host; h++) {
            w->h_nbac[h] = 0;
            if (w->h_cap[h] == 0) w->h_cap[h] = w->h_nstr[h] + draw_excess(rg, lambda_c);   /* not reached */
        }
        for (int64_t i = 0; i < n; i++) w->h_nbac[w->b_host[i]]++;
        rec->nf = n;  rec->f_tinf = t_inf;
        rec->f_id = malloc(sizeof(int64_t) * (size_t)(n + 1));  rec->f_geno = malloc(sizeof(int32_t) * (size_t)(n + 1));
        rec->f_deme = malloc(sizeof(int32_t) * (size_t)(n + 1)); rec->f_ncoinf = malloc(sizeof(int32_t) * (size_t)(n + 1));
        rec->f_nstr = malloc(sizeof(int32_t) * (size_t)(n + 1)); rec->f_cap = malloc(sizeof(int32_t) * (size_t)(n + 1));
        if (!rec->f_id || !rec->f_geno || !rec->f_deme || !rec->f_ncoinf || !rec->f_nstr || !rec->f_cap) {
            ret = NFDS_ENOMEM; goto done;
        }
        for (int64_t i = 0; i < n; i++) {
            const int32_t hh = w->b_host[i];
            rec->f_id[i] = w->h_id[hh];  rec->f_geno[i] = w->b_gen[i];  rec->f_deme[i] = w->h_deme[hh];
            rec->f_ncoinf[i] = w->h_nbac[hh];  rec->f_nstr[i] = w->h_nstr[hh];  rec->f_cap[i] = w->h_cap[hh];
        }
    }

done:
    if (dist) {
        if (ret == NFDS_OK)         *dist = isfinite(dsum) ? dsum : worst;
        else if (ret == NFDS_EARLY) *dist = dsum;          /* a lower bound, already >= eps */
        else                        *dist = worst;
    }
    ws_free(w, nD);
    return ret;
}
