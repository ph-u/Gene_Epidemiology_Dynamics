/*
 * nfds_r.c — R glue for the shared simulation core (nfds_core.c).
 *
 * R cannot call a plain C function with structs directly, so this file
 * translates R objects (a named list of prepared data, numeric vectors) into
 * the nfds_data struct, calls nfds_simulate(), and turns the results back
 * into R objects.  It contains NO model logic.
 *
 * Built by build.sh with  R CMD SHLIB -o lib/nfds_r.so nfds_r.c nfds_core.c
 * and loaded by src_v2_r/nfds.r with dyn.load().
 *
 * R entry point:
 *   .Call("nfds_sim_R", data, theta, seed, obs, eps, max_hist)
 *     data      named list made by nfds_core_data() in nfds.r (0-based indices)
 *     theta     numeric, prior units, order as in nfds_core.h
 *     seed      numeric(2): low and high 32-bit halves of the 64-bit seed
 *     obs       numeric matrix (observed statistic) or NULL
 *     eps       numeric(1): early-stop threshold (Inf = always finish)
 *     max_hist  integer(1): 0 = no records; > 0 = keep history (per month cap)
 *   returns list(code, ss, dist, rec)   (rec = NULL unless max_hist > 0)
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include "nfds_core.h"

/* Look up element `name` of list `x`; error if missing or of the wrong type. */
static SEXP el(SEXP x, const char *name, SEXPTYPE type) {
    SEXP nms = Rf_getAttrib(x, R_NamesSymbol);
    for (R_xlen_t i = 0; i < Rf_xlength(x); i++)
        if (strcmp(CHAR(STRING_ELT(nms, i)), name) == 0) {
            SEXP v = VECTOR_ELT(x, i);
            if (TYPEOF(v) != type) Rf_error("nfds core data: '%s' has the wrong type", name);
            return v;
        }
    Rf_error("nfds core data: '%s' is missing", name);
    return R_NilValue;
}
static int32_t ival(SEXP x, const char *name) { return INTEGER(el(x, name, INTSXP))[0]; }

SEXP nfds_sim_R(SEXP data, SEXP theta, SEXP seed, SEXP obs, SEXP eps, SEXP max_hist) {
    nfds_data D;
    D.eqm_dates = INTEGER(el(data, "eqm_dates", INTSXP));
    D.nobs      = INTEGER(el(data, "nobs", INTSXP));
    D.G0        = REAL(el(data, "G0", REALSXP));
    D.eqm_pre   = REAL(el(data, "eqm_pre", REALSXP));
    D.sel_rank  = INTEGER(el(data, "sel_rank", INTSXP));
    D.VT        = REAL(el(data, "VT", REALSXP));
    D.vstart    = REAL(el(data, "vstart", REALSXP));
    D.a_coh     = REAL(el(data, "a_coh", REALSXP));
    D.u_pt      = REAL(el(data, "u_pt", REALSXP));
    D.a_lev     = REAL(el(data, "a_lev", REALSXP));
    D.a_prob    = REAL(el(data, "a_prob", REALSXP));
    D.kD        = REAL(el(data, "kD", REALSXP));
    D.n_init    = INTEGER(el(data, "n_init", INTSXP));
    D.pre_off   = INTEGER(el(data, "pre_off", INTSXP));
    D.pre_gen   = INTEGER(el(data, "pre_gen", INTSXP));
    D.mP0       = REAL(el(data, "mP0", REALSXP));
    D.dProp     = REAL(el(data, "dProp", REALSXP));
    D.class_idx = INTEGER(el(data, "class_idx", INTSXP));
    D.k         = REAL(el(data, "k", REALSXP))[0];
    D.nG = ival(data, "nG");  D.nL = ival(data, "nL");  D.nD = ival(data, "nD");
    D.nV = ival(data, "nV");  D.nC = ival(data, "nC");  D.nA = ival(data, "nA");
    D.nT = ival(data, "nT");  D.t_min = ival(data, "t_min");  D.n_gen = ival(data, "n_gen");
    D.mean_std = ival(data, "mean_std");

    if (TYPEOF(theta) != REALSXP) Rf_error("theta must be numeric");
    if (TYPEOF(seed) != REALSXP || Rf_xlength(seed) != 2) Rf_error("seed must be numeric(2)");
    const uint64_t s = ((uint64_t)REAL(seed)[1] << 32) | (uint64_t)REAL(seed)[0];
    const double  *ob = Rf_isNull(obs) ? NULL : REAL(obs);
    const int64_t  mh = (int64_t)Rf_asInteger(max_hist);
    const int64_t  nR = (int64_t)D.nC * D.nD;

    SEXP ss = PROTECT(Rf_allocMatrix(INTSXP, (int)nR, D.nT));
    double dist = NAN;
    nfds_record rec;  memset(&rec, 0, sizeof(rec));  rec.max_hist = mh;

    const int32_t code = nfds_simulate(&D, REAL(theta), (int32_t)Rf_xlength(theta), s,
                                       INTEGER(ss), ob, Rf_asReal(eps), &dist,
                                       mh > 0 ? &rec : NULL);
    if (code < 0) { nfds_record_free(&rec); UNPROTECT(1); Rf_error("nfds_simulate: input error %d", code); }

    SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 4));
    SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(code));  SET_STRING_ELT(nms, 0, Rf_mkChar("code"));
    SET_VECTOR_ELT(out, 1, ss);                      SET_STRING_ELT(nms, 1, Rf_mkChar("ss"));
    SET_VECTOR_ELT(out, 2, Rf_ScalarReal(dist));     SET_STRING_ELT(nms, 2, Rf_mkChar("dist"));
    SET_STRING_ELT(nms, 3, Rf_mkChar("rec"));
    if (mh > 0 && code == NFDS_OK) {
        /* Copy the records into R vectors (1-based genotype/deme, as R expects). */
        const char *rn[] = { "h_id", "h_geno", "h_deme", "h_age", "h_tinf", "h_tclr", "h_ncoinf", "h_imm",
                             "f_id", "f_geno", "f_deme", "f_ncoinf", "f_nstr", "f_cap", "f_tinf", "blocked" };
        const int nr = 16;
        SEXP r = PROTECT(Rf_allocVector(VECSXP, nr));
        SEXP rnm = PROTECT(Rf_allocVector(STRSXP, nr));
        for (int i = 0; i < nr; i++) SET_STRING_ELT(rnm, i, Rf_mkChar(rn[i]));
        const R_xlen_t nh = (R_xlen_t)rec.nh, nf = (R_xlen_t)rec.nf;
        SEXP v;
        v = Rf_allocVector(REALSXP, nh); SET_VECTOR_ELT(r, 0, v); for (R_xlen_t i = 0; i < nh; i++) REAL(v)[i] = (double)rec.h_id[i];
        v = Rf_allocVector(INTSXP, nh);  SET_VECTOR_ELT(r, 1, v); for (R_xlen_t i = 0; i < nh; i++) INTEGER(v)[i] = rec.h_geno[i] + 1;
        v = Rf_allocVector(INTSXP, nh);  SET_VECTOR_ELT(r, 2, v); for (R_xlen_t i = 0; i < nh; i++) INTEGER(v)[i] = rec.h_deme[i] + 1;
        v = Rf_allocVector(REALSXP, nh); SET_VECTOR_ELT(r, 3, v); for (R_xlen_t i = 0; i < nh; i++) REAL(v)[i] = rec.h_age[i];
        v = Rf_allocVector(INTSXP, nh);  SET_VECTOR_ELT(r, 4, v); for (R_xlen_t i = 0; i < nh; i++) INTEGER(v)[i] = rec.h_tinf[i];
        v = Rf_allocVector(INTSXP, nh);  SET_VECTOR_ELT(r, 5, v); for (R_xlen_t i = 0; i < nh; i++) INTEGER(v)[i] = rec.h_tclr[i];
        v = Rf_allocVector(INTSXP, nh);  SET_VECTOR_ELT(r, 6, v); for (R_xlen_t i = 0; i < nh; i++) INTEGER(v)[i] = rec.h_ncoinf[i];
        v = Rf_allocVector(LGLSXP, nh);  SET_VECTOR_ELT(r, 7, v); for (R_xlen_t i = 0; i < nh; i++) LOGICAL(v)[i] = rec.h_imm[i];
        v = Rf_allocVector(REALSXP, nf); SET_VECTOR_ELT(r, 8, v); for (R_xlen_t i = 0; i < nf; i++) REAL(v)[i] = (double)rec.f_id[i];
        v = Rf_allocVector(INTSXP, nf);  SET_VECTOR_ELT(r, 9, v); for (R_xlen_t i = 0; i < nf; i++) INTEGER(v)[i] = rec.f_geno[i] + 1;
        v = Rf_allocVector(INTSXP, nf);  SET_VECTOR_ELT(r, 10, v); for (R_xlen_t i = 0; i < nf; i++) INTEGER(v)[i] = rec.f_deme[i] + 1;
        v = Rf_allocVector(INTSXP, nf);  SET_VECTOR_ELT(r, 11, v); for (R_xlen_t i = 0; i < nf; i++) INTEGER(v)[i] = rec.f_ncoinf[i];
        v = Rf_allocVector(INTSXP, nf);  SET_VECTOR_ELT(r, 12, v); for (R_xlen_t i = 0; i < nf; i++) INTEGER(v)[i] = rec.f_nstr[i];
        v = Rf_allocVector(INTSXP, nf);  SET_VECTOR_ELT(r, 13, v); for (R_xlen_t i = 0; i < nf; i++) INTEGER(v)[i] = rec.f_cap[i];
        SET_VECTOR_ELT(r, 14, Rf_ScalarInteger(rec.f_tinf));
        v = Rf_allocVector(REALSXP, rec.nmonth); SET_VECTOR_ELT(r, 15, v);
        for (R_xlen_t i = 0; i < rec.nmonth; i++) REAL(v)[i] = (double)rec.blocked[i];
        Rf_setAttrib(r, R_NamesSymbol, rnm);
        SET_VECTOR_ELT(out, 3, r);
        UNPROTECT(2);
    } else {
        SET_VECTOR_ELT(out, 3, R_NilValue);
    }
    nfds_record_free(&rec);
    Rf_setAttrib(out, R_NamesSymbol, nms);
    UNPROTECT(3);
    return out;
}

/* .Call("nfds_lambda_c_R", q) -> lambda_c (vectorised), = nfds_lambda_c() */
SEXP nfds_lambda_c_R(SEXP q) {
    const R_xlen_t n = Rf_xlength(q);
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    for (R_xlen_t i = 0; i < n; i++) REAL(out)[i] = nfds_lambda_c(REAL(q)[i]);
    UNPROTECT(1);
    return out;
}

static const R_CallMethodDef callMethods[] = {
    { "nfds_sim_R",      (DL_FUNC) &nfds_sim_R,      6 },
    { "nfds_lambda_c_R", (DL_FUNC) &nfds_lambda_c_R, 1 },
    { NULL, NULL, 0 }
};

void R_init_nfds_r(DllInfo *dll) {
    R_registerRoutines(dll, NULL, callMethods, NULL, NULL);
    R_useDynamicSymbols(dll, TRUE);
}
