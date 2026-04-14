#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_lander_green(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_haploid_hmm(SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"C_lander_green", (DL_FUNC) &C_lander_green, 9},
    {"C_haploid_hmm",  (DL_FUNC) &C_haploid_hmm,  5},
    {NULL, NULL, 0}
};

void R_init_rgenehunter(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
