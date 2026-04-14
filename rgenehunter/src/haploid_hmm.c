/*
 * 2-state HMM for haploid progeny from a diploid parent
 *
 * Each progeny independently inherits one of two parental haplotypes
 * at each locus, with recombination between adjacent markers.
 *
 * States: 0 = haplotype A, 1 = haplotype B
 * Transition: P(switch) = theta, P(stay) = 1 - theta
 * Emission: P(obs | correct hap) = 1 - err, P(obs | wrong hap) = err
 *
 * Runs N independent 2-state HMMs in O(N * M) total time.
 */

#include <R.h>
#include <Rinternals.h>
#include <math.h>

/* ------------------------------------------------------------------ */
/*  Per-progeny forward-backward + Viterbi                            */
/* ------------------------------------------------------------------ */

static void haploid_fb_one(
    const int *hap_a,      /* parental haplotype A: length M, 1-indexed */
    const int *hap_b,      /* parental haplotype B: length M, 1-indexed */
    const int *obs,        /* observed alleles this progeny: length M, 1-indexed, 0=missing */
    const double *theta,   /* recomb fractions: length M-1 */
    double error_rate,
    int M,
    double *post_a,        /* output: P(hap A) at each marker, length M */
    double *xover,         /* output: P(crossover) between m and m+1, length M-1 */
    int    *viterbi,       /* output: 1=hap A, 2=hap B at each marker, length M */
    double *log_lik_out    /* output: scalar log-likelihood */
)
{
    double fwd_a[M], fwd_b[M];
    double bwd_a[M], bwd_b[M];
    double emit_a[M], emit_b[M];
    double scale_f[M];
    double log_lik = 0.0;

    /* ---- Compute emissions ---- */
    for (int m = 0; m < M; m++) {
        if (obs[m] == 0 || hap_a[m] == hap_b[m]) {
            /* Missing data or homozygous parent: uninformative */
            emit_a[m] = 1.0;
            emit_b[m] = 1.0;
        } else if (obs[m] == hap_a[m]) {
            emit_a[m] = 1.0 - error_rate;
            emit_b[m] = error_rate;
        } else if (obs[m] == hap_b[m]) {
            emit_a[m] = error_rate;
            emit_b[m] = 1.0 - error_rate;
        } else {
            /* Allele matches neither parental haplotype: error */
            emit_a[m] = error_rate;
            emit_b[m] = error_rate;
        }
    }

    /* ---- Scaled forward pass ---- */
    fwd_a[0] = 0.5 * emit_a[0];
    fwd_b[0] = 0.5 * emit_b[0];
    scale_f[0] = fwd_a[0] + fwd_b[0];
    if (scale_f[0] > 0.0) {
        fwd_a[0] /= scale_f[0];
        fwd_b[0] /= scale_f[0];
    }

    for (int m = 1; m < M; m++) {
        double th = theta[m - 1];
        double keep = 1.0 - th;
        double pred_a = keep * fwd_a[m - 1] + th * fwd_b[m - 1];
        double pred_b = th * fwd_a[m - 1] + keep * fwd_b[m - 1];
        fwd_a[m] = emit_a[m] * pred_a;
        fwd_b[m] = emit_b[m] * pred_b;
        scale_f[m] = fwd_a[m] + fwd_b[m];
        if (scale_f[m] > 0.0) {
            fwd_a[m] /= scale_f[m];
            fwd_b[m] /= scale_f[m];
        }
    }

    /* Log-likelihood */
    for (int m = 0; m < M; m++)
        log_lik += log(scale_f[m] > 0.0 ? scale_f[m] : 1e-300);

    /* ---- Scaled backward pass ---- */
    bwd_a[M - 1] = 1.0;
    bwd_b[M - 1] = 1.0;

    for (int m = M - 2; m >= 0; m--) {
        double th = theta[m];
        double keep = 1.0 - th;
        bwd_a[m] = keep * emit_a[m + 1] * bwd_a[m + 1]
                  + th   * emit_b[m + 1] * bwd_b[m + 1];
        bwd_b[m] = th   * emit_a[m + 1] * bwd_a[m + 1]
                  + keep * emit_b[m + 1] * bwd_b[m + 1];
        double bs = bwd_a[m] + bwd_b[m];
        if (bs > 0.0) {
            bwd_a[m] /= bs;
            bwd_b[m] /= bs;
        }
    }

    /* ---- Posteriors ---- */
    for (int m = 0; m < M; m++) {
        double pa = fwd_a[m] * bwd_a[m];
        double pb = fwd_b[m] * bwd_b[m];
        double z = pa + pb;
        post_a[m] = (z > 0.0) ? pa / z : 0.5;
    }

    /* ---- Crossover probabilities ---- */
    for (int m = 0; m < M - 1; m++) {
        double th = theta[m];
        double keep = 1.0 - th;
        /* P(s, s' | data) ∝ fwd[s][m] * T[s][s'] * emit[s'][m+1] * bwd[s'][m+1] */
        double aa = fwd_a[m] * keep  * emit_a[m + 1] * bwd_a[m + 1];
        double ab = fwd_a[m] * th    * emit_b[m + 1] * bwd_b[m + 1];
        double ba = fwd_b[m] * th    * emit_a[m + 1] * bwd_a[m + 1];
        double bb = fwd_b[m] * keep  * emit_b[m + 1] * bwd_b[m + 1];
        double z = aa + ab + ba + bb;
        xover[m] = (z > 0.0) ? (ab + ba) / z : 0.0;
    }

    /* ---- Viterbi ---- */
    {
        double da, db;
        int trace_a[M], trace_b[M]; /* 0 = came from A, 1 = came from B */

        da = 0.5 * emit_a[0];
        db = 0.5 * emit_b[0];
        double ds = da + db;
        if (ds > 0.0) { da /= ds; db /= ds; }
        trace_a[0] = 0; trace_b[0] = 1;

        for (int m = 1; m < M; m++) {
            double th = theta[m - 1];
            double keep = 1.0 - th;

            double a_from_a = keep * da;
            double a_from_b = th   * db;
            double b_from_a = th   * da;
            double b_from_b = keep * db;

            double new_da, new_db;
            if (a_from_a >= a_from_b) {
                new_da = emit_a[m] * a_from_a;
                trace_a[m] = 0;
            } else {
                new_da = emit_a[m] * a_from_b;
                trace_a[m] = 1;
            }
            if (b_from_b >= b_from_a) {
                new_db = emit_b[m] * b_from_b;
                trace_b[m] = 1;
            } else {
                new_db = emit_b[m] * b_from_a;
                trace_b[m] = 0;
            }

            ds = new_da + new_db;
            if (ds > 0.0) { da = new_da / ds; db = new_db / ds; }
            else { da = new_da; db = new_db; }
        }

        /* Backtrace */
        viterbi[M - 1] = (da >= db) ? 1 : 2;
        for (int m = M - 2; m >= 0; m--) {
            if (viterbi[m + 1] == 1)
                viterbi[m] = (trace_a[m + 1] == 0) ? 1 : 2;
            else
                viterbi[m] = (trace_b[m + 1] == 1) ? 2 : 1;
        }
    }

    *log_lik_out = log_lik;
}

/* ------------------------------------------------------------------ */
/*  R-callable: process all progeny                                   */
/* ------------------------------------------------------------------ */

SEXP C_haploid_hmm(SEXP s_hap_a, SEXP s_hap_b,
                   SEXP s_progeny, SEXP s_theta, SEXP s_error_rate)
{
    int M = LENGTH(s_hap_a);
    const int *hap_a = INTEGER(s_hap_a);
    const int *hap_b = INTEGER(s_hap_b);
    const double *theta = REAL(s_theta);
    double error_rate = REAL(s_error_rate)[0];

    SEXP pdim = getAttrib(s_progeny, R_DimSymbol);
    int N = INTEGER(pdim)[0]; /* rows = progeny */
    /* columns = markers, column-major: progeny[col * N + row] */
    const int *prog = INTEGER(s_progeny);

    if (LENGTH(s_theta) != M - 1)
        error("theta must have length n_markers - 1");

    /* Allocate outputs */
    SEXP s_post, s_vit, s_xover, s_ll;
    PROTECT(s_post  = allocMatrix(REALSXP, N, M));       /* N x M */
    PROTECT(s_vit   = allocMatrix(INTSXP,  N, M));       /* N x M */
    PROTECT(s_xover = allocMatrix(REALSXP, N, M - 1));   /* N x (M-1) */
    PROTECT(s_ll    = allocVector(REALSXP, N));

    double *post  = REAL(s_post);
    int    *vit   = INTEGER(s_vit);
    double *xover = REAL(s_xover);
    double *ll    = REAL(s_ll);

    /* Temporary per-progeny observation vector */
    int *obs = (int *)R_alloc(M, sizeof(int));
    double *pa_tmp  = (double *)R_alloc(M, sizeof(double));
    double *xo_tmp  = (double *)R_alloc(M - 1 > 0 ? M - 1 : 1, sizeof(double));
    int    *vi_tmp  = (int *)R_alloc(M, sizeof(int));

    for (int i = 0; i < N; i++) {
        /* Extract this progeny's observations (column-major) */
        for (int m = 0; m < M; m++)
            obs[m] = prog[m * N + i];

        double this_ll;
        haploid_fb_one(hap_a, hap_b, obs, theta, error_rate, M,
                       pa_tmp, xo_tmp, vi_tmp, &this_ll);

        /* Store results in column-major matrices */
        for (int m = 0; m < M; m++) {
            post[m * N + i] = pa_tmp[m];
            vit[m * N + i]  = vi_tmp[m];
        }
        for (int m = 0; m < M - 1; m++)
            xover[m * N + i] = xo_tmp[m];

        ll[i] = this_ll;
    }

    /* Package */
    SEXP result, names;
    PROTECT(result = allocVector(VECSXP, 4));
    PROTECT(names  = allocVector(STRSXP, 4));

    SET_VECTOR_ELT(result, 0, s_post);
    SET_VECTOR_ELT(result, 1, s_vit);
    SET_VECTOR_ELT(result, 2, s_xover);
    SET_VECTOR_ELT(result, 3, s_ll);

    SET_STRING_ELT(names, 0, mkChar("posterior_a"));
    SET_STRING_ELT(names, 1, mkChar("viterbi"));
    SET_STRING_ELT(names, 2, mkChar("crossover_prob"));
    SET_STRING_ELT(names, 3, mkChar("log_lik"));

    setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(6);
    return result;
}
