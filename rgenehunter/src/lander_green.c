/*
 * Lander-Green Hidden Markov Model for linkage analysis
 *
 * Clean C implementation of the HMM from:
 *   Lander & Green (1987) PNAS 84:2363-2367
 * as used in GeneHunter (Kruglyak et al., 1996).
 *
 * States:  inheritance vectors (2^n_bits, where n_bits = 2 * n_nonfounders)
 * Obs:     genotype data at each marker
 * Trans:   independent per-meiosis recombination (butterfly computation)
 * Emit:    founder allele enumeration with genotype constraints
 */

#include <R.h>
#include <Rinternals.h>
#include <string.h>
#include <math.h>

#define MAX_BITS 24
#define MAX_FOUNDER_SLOTS 64

/* ------------------------------------------------------------------ */
/*  Allele source tracing                                             */
/* ------------------------------------------------------------------ */

/*
 * For inheritance vector 'iv', determine which founder allele slot
 * each individual's two alleles descend from.
 *
 * Founder allele slots are numbered: founder_idx[i]*2+0 (paternal)
 *                                    founder_idx[i]*2+1 (maternal)
 *
 * Individuals MUST be in topological order (parents before children).
 */
static void trace_alleles(int iv, int n_ind,
                          const int *father, const int *mother,
                          const int *is_founder, const int *founder_idx,
                          const int *nf_bit,
                          int *source_pat, int *source_mat)
{
    for (int i = 0; i < n_ind; i++) {
        if (is_founder[i]) {
            source_pat[i] = founder_idx[i] * 2;
            source_mat[i] = founder_idx[i] * 2 + 1;
        } else {
            int bit = nf_bit[i];
            int pat_choice = (iv >> (2 * bit)) & 1;
            int mat_choice = (iv >> (2 * bit + 1)) & 1;
            int dad = father[i];
            int mom = mother[i];
            source_pat[i] = pat_choice ? source_mat[dad] : source_pat[dad];
            source_mat[i] = mat_choice ? source_mat[mom] : source_pat[mom];
        }
    }
}

/* ------------------------------------------------------------------ */
/*  Recursive founder allele enumeration for emission probabilities   */
/* ------------------------------------------------------------------ */

/*
 * Recursively assign alleles to constrained founder slots.
 * Returns sum of allele-frequency products over all assignments
 * consistent with observed genotypes.
 */
static double enumerate_alleles(int slot, int n_slots, int n_alleles,
                                const double *freqs, int *assignment,
                                int n_cons,
                                const int *cs_a, const int *cs_b,
                                const int *co_a, const int *co_b)
{
    if (slot == n_slots) {
        /* All slots assigned -- return product of frequencies */
        double prob = 1.0;
        for (int s = 0; s < n_slots; s++)
            prob *= freqs[assignment[s]];
        return prob;
    }

    double total = 0.0;
    for (int a = 0; a < n_alleles; a++) {
        assignment[slot] = a;

        /* Prune: check every constraint that involves this slot */
        int ok = 1;
        for (int c = 0; c < n_cons && ok; c++) {
            int sa = cs_a[c], sb = cs_b[c];
            if (sa != slot && sb != slot) continue;

            int other = (sa == slot) ? sb : sa;
            if (assignment[other] < 0) {
                /* Only one side assigned -- partial check:
                   this allele must appear in the observed pair */
                int oa = co_a[c], ob = co_b[c];
                if (a != oa && a != ob) ok = 0;
            } else {
                /* Both sides assigned -- full check */
                int ga = assignment[sa], gb = assignment[sb];
                int oa = co_a[c], ob = co_b[c];
                if (!((ga == oa && gb == ob) || (ga == ob && gb == oa)))
                    ok = 0;
            }
        }

        if (ok)
            total += enumerate_alleles(slot + 1, n_slots, n_alleles, freqs,
                                       assignment, n_cons,
                                       cs_a, cs_b, co_a, co_b);
    }
    assignment[slot] = -1;
    return total;
}

/* ------------------------------------------------------------------ */
/*  Emission probability for one IV at one marker                     */
/* ------------------------------------------------------------------ */

static double emission_one(int iv, int marker, int n_ind, int n_founders,
                           const int *father, const int *mother,
                           const int *is_founder, const int *founder_idx,
                           const int *nf_bit,
                           const int *geno, int n_ind_r, int n_markers,
                           int n_alleles, const double *allele_freqs)
{
    int source_pat[256], source_mat[256]; /* safe for pedigrees up to 256 */
    if (n_ind > 256) error("Pedigree too large (max 256 individuals)");

    trace_alleles(iv, n_ind, father, mother, is_founder, founder_idx, nf_bit,
                  source_pat, source_mat);

    /* Build constraints from observed genotypes */
    int n_cons = 0;
    int cs_a[256], cs_b[256], co_a[256], co_b[256];

    for (int i = 0; i < n_ind; i++) {
        /* geno is column-major: geno[col * n_ind_r + row] */
        int a1 = geno[(2 * marker) * n_ind_r + i];
        int a2 = geno[(2 * marker + 1) * n_ind_r + i];
        if (a1 == 0 || a2 == 0) continue; /* missing */
        cs_a[n_cons] = source_pat[i];
        cs_b[n_cons] = source_mat[i];
        co_a[n_cons] = a1 - 1; /* 0-index */
        co_b[n_cons] = a2 - 1;
        n_cons++;
    }

    if (n_cons == 0) return 1.0; /* no data -- uniform */

    /* Identify constrained founder allele slots */
    int n_slots = 2 * n_founders;
    int slot_used[MAX_FOUNDER_SLOTS];
    memset(slot_used, 0, n_slots * sizeof(int));
    for (int c = 0; c < n_cons; c++) {
        slot_used[cs_a[c]] = 1;
        slot_used[cs_b[c]] = 1;
    }

    int cslots[MAX_FOUNDER_SLOTS]; /* constrained slot indices */
    int slot_map[MAX_FOUNDER_SLOTS];
    int n_cslots = 0;
    memset(slot_map, -1, sizeof(slot_map));
    for (int s = 0; s < n_slots; s++) {
        if (slot_used[s]) {
            slot_map[s] = n_cslots;
            cslots[n_cslots] = s;
            n_cslots++;
        }
    }
    (void)cslots; /* suppress unused warning */

    /* Remap constraint slot indices */
    int rcs_a[256], rcs_b[256];
    for (int c = 0; c < n_cons; c++) {
        rcs_a[c] = slot_map[cs_a[c]];
        rcs_b[c] = slot_map[cs_b[c]];
    }

    int assignment[MAX_FOUNDER_SLOTS];
    for (int s = 0; s < n_cslots; s++) assignment[s] = -1;

    return enumerate_alleles(0, n_cslots, n_alleles, allele_freqs,
                             assignment, n_cons,
                             rcs_a, rcs_b, co_a, co_b);
}

/* ------------------------------------------------------------------ */
/*  Butterfly transition (independent per-meiosis recombination)      */
/* ------------------------------------------------------------------ */

/*
 * Apply recombination transition to a probability vector using the
 * butterfly (Walsh-Hadamard) trick.  Each bit (meiosis) recombines
 * independently with probability theta.
 *
 * Cost: O(n_bits * n_states) instead of O(n_states^2).
 */
static void sum_butterfly(double *vec, int n_states, int n_bits, double theta)
{
    double keep = 1.0 - theta;
    for (int j = 0; j < n_bits; j++) {
        int mask = 1 << j;
        for (int v = 0; v < n_states; v++) {
            if (v & mask) continue; /* process each pair once */
            int v0 = v;
            int v1 = v | mask;
            double a = vec[v0], b = vec[v1];
            vec[v0] = keep * a + theta * b;
            vec[v1] = theta * a + keep * b;
        }
    }
}

/*
 * Viterbi butterfly: same structure but max instead of sum.
 * Records per-bit recombination choices for backtrace.
 *
 * recomb_out: int array of size n_bits * n_states.
 *   recomb_out[j * n_states + v] = 1 if bit j recombined for target v.
 */
static void max_butterfly(double *vec, int n_states, int n_bits, double theta,
                          int *recomb_out)
{
    double keep = 1.0 - theta;
    for (int j = 0; j < n_bits; j++) {
        int mask = 1 << j;
        int off = j * n_states;
        /* Need old values before overwrite */
        double *old = (double *)R_alloc(n_states, sizeof(double));
        memcpy(old, vec, n_states * sizeof(double));
        for (int v = 0; v < n_states; v++) {
            int partner = v ^ mask;
            double same  = keep  * old[v];
            double flipped = theta * old[partner];
            if (same >= flipped) {
                vec[v] = same;
                recomb_out[off + v] = 0;
            } else {
                vec[v] = flipped;
                recomb_out[off + v] = 1;
            }
        }
    }
}

/* Backtrace one step: recover predecessor state from Viterbi choices */
static int viterbi_predecessor(int v, int n_bits, const int *recomb,
                               int n_states)
{
    int s = v;
    for (int j = n_bits - 1; j >= 0; j--) {
        if (recomb[j * n_states + s])
            s ^= (1 << j);
    }
    return s;
}

/* ------------------------------------------------------------------ */
/*  Normalize a vector, return the sum (scaling factor)               */
/* ------------------------------------------------------------------ */

static double normalize(double *vec, int n)
{
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += vec[i];
    if (sum > 0.0) {
        double inv = 1.0 / sum;
        for (int i = 0; i < n; i++) vec[i] *= inv;
    }
    return sum;
}

/* ------------------------------------------------------------------ */
/*  Main R-callable function                                          */
/* ------------------------------------------------------------------ */

SEXP C_lander_green(SEXP s_father, SEXP s_mother, SEXP s_is_founder,
                    SEXP s_founder_idx, SEXP s_nf_bit,
                    SEXP s_geno, SEXP s_n_alleles, SEXP s_allele_freqs,
                    SEXP s_theta)
{
    /* ---- Unpack inputs ---- */
    int n_ind = LENGTH(s_father);
    const int *father     = INTEGER(s_father);
    const int *mother     = INTEGER(s_mother);
    const int *is_founder = INTEGER(s_is_founder);
    const int *founder_idx = INTEGER(s_founder_idx);
    const int *nf_bit     = INTEGER(s_nf_bit);

    /* geno: n_ind x (2 * n_markers), column-major */
    SEXP gdim = getAttrib(s_geno, R_DimSymbol);
    int n_ind_r   = INTEGER(gdim)[0];
    int n_geno_cols = INTEGER(gdim)[1];
    int n_markers = n_geno_cols / 2;
    const int *geno = INTEGER(s_geno);

    const int *n_alleles_vec = INTEGER(s_n_alleles);
    int n_theta = LENGTH(s_theta);
    const double *theta = REAL(s_theta);

    if (n_theta != n_markers - 1)
        error("theta must have length n_markers - 1");

    /* Count founders / non-founders */
    int n_founders = 0, n_nf = 0;
    for (int i = 0; i < n_ind; i++) {
        if (is_founder[i]) n_founders++;
        else n_nf++;
    }

    int n_bits = 2 * n_nf;
    if (n_bits > MAX_BITS)
        error("Pedigree too large: %d bits (max %d)", n_bits, MAX_BITS);
    int n_states = 1 << n_bits;

    /* ---- Allocate output matrices ---- */
    /* All matrices: n_markers rows x n_states columns (column-major) */
    SEXP s_emission, s_forward, s_backward, s_posterior;
    SEXP s_viterbi, s_loglik, s_scale, s_nbits;

    PROTECT(s_emission  = allocMatrix(REALSXP, n_markers, n_states));
    PROTECT(s_forward   = allocMatrix(REALSXP, n_markers, n_states));
    PROTECT(s_backward  = allocMatrix(REALSXP, n_markers, n_states));
    PROTECT(s_posterior  = allocMatrix(REALSXP, n_markers, n_states));
    PROTECT(s_viterbi   = allocVector(INTSXP, n_markers));
    PROTECT(s_loglik    = allocVector(REALSXP, 1));
    PROTECT(s_scale     = allocVector(REALSXP, n_markers));
    PROTECT(s_nbits     = allocVector(INTSXP, 1));

    double *emission  = REAL(s_emission);
    double *forward   = REAL(s_forward);
    double *backward  = REAL(s_backward);
    double *posterior  = REAL(s_posterior);
    int    *viterbi   = INTEGER(s_viterbi);
    double *loglik    = REAL(s_loglik);
    double *scale     = REAL(s_scale);

    INTEGER(s_nbits)[0] = n_bits;

    /* ---- Compute emission matrix ---- */
    for (int m = 0; m < n_markers; m++) {
        int na = n_alleles_vec[m];
        const double *freqs = REAL(VECTOR_ELT(s_allele_freqs, m));

        for (int v = 0; v < n_states; v++) {
            double e = emission_one(v, m, n_ind, n_founders,
                                    father, mother, is_founder,
                                    founder_idx, nf_bit,
                                    geno, n_ind_r, n_markers,
                                    na, freqs);
            emission[v * n_markers + m] = e; /* col-major */
        }
    }

    /* ---- Forward pass (scaled) ---- */
    /* Temp vector for per-state forward probs at current marker */
    double *fwd_vec = (double *)R_alloc(n_states, sizeof(double));

    /* Initialize at marker 0: uniform prior * emission */
    for (int v = 0; v < n_states; v++)
        fwd_vec[v] = emission[v * n_markers + 0];
    scale[0] = normalize(fwd_vec, n_states);

    for (int v = 0; v < n_states; v++)
        forward[v * n_markers + 0] = fwd_vec[v];

    /* Propagate */
    for (int m = 1; m < n_markers; m++) {
        sum_butterfly(fwd_vec, n_states, n_bits, theta[m - 1]);
        for (int v = 0; v < n_states; v++)
            fwd_vec[v] *= emission[v * n_markers + m];
        scale[m] = normalize(fwd_vec, n_states);

        for (int v = 0; v < n_states; v++)
            forward[v * n_markers + m] = fwd_vec[v];
    }

    /* ---- Backward pass (scaled) ---- */
    double *bwd_vec = (double *)R_alloc(n_states, sizeof(double));

    /* Initialize at last marker: uniform */
    for (int v = 0; v < n_states; v++)
        bwd_vec[v] = 1.0;
    normalize(bwd_vec, n_states);

    for (int v = 0; v < n_states; v++)
        backward[v * n_markers + (n_markers - 1)] = bwd_vec[v];

    /* Propagate backward */
    for (int m = n_markers - 2; m >= 0; m--) {
        /* bwd_vec currently holds backward at m+1.
           Multiply by emission at m+1, then apply transition */
        for (int v = 0; v < n_states; v++)
            bwd_vec[v] *= emission[v * n_markers + (m + 1)];
        sum_butterfly(bwd_vec, n_states, n_bits, theta[m]);
        normalize(bwd_vec, n_states);

        for (int v = 0; v < n_states; v++)
            backward[v * n_markers + m] = bwd_vec[v];
    }

    /* ---- Posterior = forward * backward, normalized ---- */
    for (int m = 0; m < n_markers; m++) {
        double sum = 0.0;
        for (int v = 0; v < n_states; v++) {
            double p = forward[v * n_markers + m] * backward[v * n_markers + m];
            posterior[v * n_markers + m] = p;
            sum += p;
        }
        if (sum > 0.0) {
            double inv = 1.0 / sum;
            for (int v = 0; v < n_states; v++)
                posterior[v * n_markers + m] *= inv;
        }
    }

    /* ---- Log-likelihood from forward scaling factors ---- */
    double ll = 0.0;
    for (int m = 0; m < n_markers; m++)
        ll += log(scale[m] > 0.0 ? scale[m] : 1e-300);
    loglik[0] = ll;

    /* ---- Viterbi ---- */
    double *delta = (double *)R_alloc(n_states, sizeof(double));
    /* recomb storage: n_markers * n_bits * n_states */
    int total_recomb = n_markers * n_bits * n_states;
    int *recomb_all = (int *)R_alloc(total_recomb, sizeof(int));
    memset(recomb_all, 0, total_recomb * sizeof(int));

    /* Initialize */
    for (int v = 0; v < n_states; v++)
        delta[v] = emission[v * n_markers + 0];
    normalize(delta, n_states);

    /* Forward Viterbi */
    for (int m = 1; m < n_markers; m++) {
        int *recomb_m = recomb_all + m * n_bits * n_states;
        max_butterfly(delta, n_states, n_bits, theta[m - 1], recomb_m);
        for (int v = 0; v < n_states; v++)
            delta[v] *= emission[v * n_markers + m];
        normalize(delta, n_states);
    }

    /* Find best final state */
    int best = 0;
    for (int v = 1; v < n_states; v++) {
        if (delta[v] > delta[best]) best = v;
    }
    viterbi[n_markers - 1] = best + 1; /* 1-indexed for R */

    /* Backtrace */
    for (int m = n_markers - 2; m >= 0; m--) {
        int *recomb_m1 = recomb_all + (m + 1) * n_bits * n_states;
        int cur = viterbi[m + 1] - 1; /* back to 0-indexed */
        int pred = viterbi_predecessor(cur, n_bits, recomb_m1, n_states);
        viterbi[m] = pred + 1; /* 1-indexed */
    }

    /* ---- Package results ---- */
    SEXP result, names;
    PROTECT(result = allocVector(VECSXP, 8));
    PROTECT(names  = allocVector(STRSXP, 8));

    SET_VECTOR_ELT(result, 0, s_emission);
    SET_VECTOR_ELT(result, 1, s_forward);
    SET_VECTOR_ELT(result, 2, s_backward);
    SET_VECTOR_ELT(result, 3, s_posterior);
    SET_VECTOR_ELT(result, 4, s_viterbi);
    SET_VECTOR_ELT(result, 5, s_loglik);
    SET_VECTOR_ELT(result, 6, s_scale);
    SET_VECTOR_ELT(result, 7, s_nbits);

    SET_STRING_ELT(names, 0, mkChar("emission"));
    SET_STRING_ELT(names, 1, mkChar("forward"));
    SET_STRING_ELT(names, 2, mkChar("backward"));
    SET_STRING_ELT(names, 3, mkChar("posterior"));
    SET_STRING_ELT(names, 4, mkChar("viterbi_path"));
    SET_STRING_ELT(names, 5, mkChar("log_likelihood"));
    SET_STRING_ELT(names, 6, mkChar("scale_factors"));
    SET_STRING_ELT(names, 7, mkChar("n_bits"));

    setAttrib(result, R_NamesSymbol, names);

    UNPROTECT(10); /* 8 outputs + result + names */
    return result;
}
