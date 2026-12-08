/*
 * nfds_core.h — the shared NFDS simulation core used by BOTH version-2 models.
 *
 *   src_v2_r/nfds.r      calls it through R's .Call()   (glue: nfds_r.c)
 *   src_v2_julia/nfds.jl calls it through Julia's ccall (no glue needed)
 *
 * Why one C core?  Until 2026-12-08 the R and Julia models each had their own
 * copy of the monthly simulation loop, and every model change had to be made
 * twice.  The loop is also where ~100 % of the run time goes.  Moving it into
 * one C file means: (1) one implementation of the model, (2) the same random
 * numbers in R and Julia for the same seed, so the two versions give IDENTICAL
 * results, and (3) compiled speed for R, which matters most there.
 *
 * Everything that only prepares data (reading files, the locus filter, the
 * observed statistic) stays in R (setup.r) and Julia (build_state).  Both hand
 * the prepared arrays to the core in the struct `nfds_data` below.
 *
 * Conventions
 *   - Matrices are COLUMN-MAJOR (R and Julia's native layout):
 *       element (i, j) of an (nrow × ncol) matrix is  M[i + nrow * j].
 *   - All indices passed in are 0-based (the R and Julia wrappers subtract 1).
 *   - Integers are 32-bit, except host IDs (64-bit, they count up all run).
 */
#ifndef NFDS_CORE_H
#define NFDS_CORE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Prepared data — built ONCE per data set by setup.r / build_state().
 * The field order is mirrored exactly by the Julia struct `CoreData` in
 * src_v2_julia/nfds.jl (18 pointers, 1 double, 10 int32): do not reorder. */
typedef struct {
    const int32_t *eqm_dates; /* nT      survey months (> 0)                      [R eQm.date]  */
    const int32_t *nobs;      /* nT*nD   isolates sequenced per survey month/deme  [R nObs]      */
    const double  *G0;        /* nG*nL   gene presence per genotype                [R G0]        */
    const double  *eqm_pre;   /* nL*nD   pre-vaccine gene frequency per deme       [R eqm.pre]   */
    const int32_t *sel_rank;  /* nL      genes, SMALLEST deviation first           [R order(selMode$strength)] */
    const double  *VT;        /* nG*nV   1 = genotype targeted by vaccine v        [R VTmat]     */
    const double  *vstart;    /* nV*nD   vaccine start month (INFINITY = never)    [R vStart]    */
    const double  *a_coh;     /* nV*nD   vaccine age window (months)               [R aCoh]      */
    const double  *u_pt;      /* nV*nD   vaccine uptake 0-1                        [R uPt]       */
    const double  *a_lev;     /* nA      possible host ages (months)               [R aLev]      */
    const double  *a_prob;    /* nA*nD   probability of each host age per deme     [R aProb]     */
    const double  *kD;        /* nD      carrying capacity per deme                [R kD]        */
    const int32_t *n_init;    /* nD      starting bacteria per deme                [R nInit]     */
    const int32_t *pre_off;   /* nD+1    deme d's pre-vaccine isolates are pre_gen[pre_off[d] .. pre_off[d+1]-1] */
    const int32_t *pre_gen;   /*         genotype of each pre-vaccine isolate      [R tag.pre]   */
    const double  *mP0;       /* nG*nD   immigrant genotype probabilities per deme [R mP0]       */
    const double  *dProp;     /* nD      share of isolates per deme                [R dProp]     */
    const int32_t *class_idx; /* nG      summary class (VT profile ; SC) per genotype [R vtsc.idx] */
    double  k;                /*         total carrying capacity                   [R k]         */
    int32_t nG, nL, nD, nV, nC, nA, nT;
    int32_t t_min;            /*         first month in the data                   [R min(eQm$Month)] */
    int32_t n_gen;            /*         last simulated month                      [R nGen]      */
    int32_t mean_std;         /*         1 = divide fitness by its mean (R meanStandardize) */
} nfds_data;

/* Optional detailed output (R keepGenotypes = TRUE, Julia SimRecord).
 * The caller sets max_hist; nfds_simulate() allocates every array, and the
 * caller MUST release them with nfds_record_free() after copying them. */
typedef struct {
    int64_t  max_hist;   /* in : at most this many cleared infections recorded per month */
    /* history book: one row per recorded clearance                              */
    int64_t  nh;         /* out: number of rows                                          */
    int64_t *h_id;       /*      host ID                                                 */
    int32_t *h_geno;     /*      genotype (0-based)                                      */
    int32_t *h_deme;     /*      deme (0-based)                                          */
    double  *h_age;      /*      host age (months)                                       */
    int32_t *h_tinf;     /*      month the infection started                             */
    int32_t *h_tclr;     /*      month it cleared                                        */
    int32_t *h_ncoinf;   /*      bacteria in the same host                               */
    int32_t *h_imm;      /*      1 = cleared by immunity (x_m), 0 = no onward transmission */
    /* final population: one row per bacterium                                   */
    int64_t  nf;
    int64_t *f_id;  int32_t *f_geno;  int32_t *f_deme;
    int32_t *f_ncoinf;   /*      bacteria in the same host                               */
    int32_t *f_nstr;     /*      distinct strains (genotypes) in the same host           */
    int32_t *f_cap;      /*      that host's strain ceiling                              */
    int32_t  f_tinf;     /*      month the final infections started                      */
    /* per simulated month t_min+1 .. n_gen                                       */
    int32_t  nmonth;
    int64_t *blocked;    /*      offspring bursts blocked by a host's strain ceiling     */
} nfds_record;

/* Return codes of nfds_simulate */
#define NFDS_OK        1   /* finished                                                    */
#define NFDS_FAIL      0   /* R would return NULL: a deme emptied, extinction or runaway  */
#define NFDS_EARLY     2   /* stopped early: partial distance already >= eps              */
#define NFDS_EBADTHETA (-1)
#define NFDS_EBADMW    (-2)
#define NFDS_ENOMEM    (-3)
#define NFDS_EBADPAR   (-4)

/* Number of parameters for nD demes and nV vaccines: 8 + nD*(nD-1) + nV */
int32_t nfds_n_theta(int32_t nD, int32_t nV);

/*
 * Run one simulation.
 *   theta  parameters in PRIOR units, order:
 *            propStrong, fSelected, wSelected, migration, coInf,
 *            paretoAlpha, x_m, lambdaC_q,
 *            mWithin_d1_d2 (d1 = 1..nD, d2 = 1..nD, d2 != d1),
 *            vSelected1 .. vSelected<nV>
 *   seed   64-bit seed of the core's own random-number generator
 *   result (nC*nD) x nT simulated counts; row (d*nC + class), column = survey month
 *   obs    the observed counts, same shape, or NULL (then *dist is not set)
 *   eps    early-stop threshold: stop as soon as the running distance >= eps
 *          (pass INFINITY to always finish)
 *   dist   out: Jensen-Shannon distance (nT*log 2 when the run failed)
 *   rec    NULL, or a record to fill (see nfds_record)
 */
int32_t nfds_simulate(const nfds_data *D, const double *theta, int32_t ntheta,
                      uint64_t seed, int32_t *result, const double *obs, double eps,
                      double *dist, nfds_record *rec);

void nfds_record_free(nfds_record *rec);

/* lambda_c = Poisson(mean 2) quantile of q (exported so R and Julia report the
 * same value in their output tables). */
double nfds_lambda_c(double q);

/* Jensen-Shannon divergence of two count vectors (= R jsd in nfds.r). */
double nfds_jsd(const double *p, const double *q, int32_t n);

#ifdef __cplusplus
}
#endif
#endif
