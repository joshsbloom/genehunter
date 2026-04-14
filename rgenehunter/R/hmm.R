#' @useDynLib rgenehunter, .registration = TRUE
NULL

#' Run the Lander-Green HMM on a pedigree
#'
#' Computes the full Hidden Markov Model underlying multipoint linkage
#' analysis using the Lander-Green algorithm.  Returns the emission
#' probabilities, forward/backward vectors, posterior inheritance-vector
#' probabilities, Viterbi (most-likely) path, and log-likelihood.
#'
#' @section Algorithm:
#' The HMM has:
#' \itemize{
#'   \item **States**: inheritance vectors -- for each non-founder, two bits
#'     indicate which parental allele was inherited (paternal / maternal).
#'     Total states = \eqn{2^{2 N_{\text{nf}}}}{2^(2 * n_nonfounders)}.
#'   \item **Transitions**: between adjacent markers, each meiosis recombines
#'     independently with probability \eqn{\theta}{theta} (the recombination
#'     fraction).  Applied efficiently via butterfly / Walsh-Hadamard
#'     transforms in \eqn{O(b \cdot 2^b)}{O(b * 2^b)} time.
#'   \item **Emissions**: probability of the observed genotypes given an
#'     inheritance vector, computed by enumerating consistent founder allele
#'     assignments weighted by allele frequencies.
#' }
#'
#' @param locus_file Path to a LINKAGE locus file, or a [gh_map] object.
#' @param pedigree_file Path to a LINKAGE pedigree file, or a data frame
#'   with pedigree columns and genotype columns.
#' @param n_markers Number of markers (required if `locus_file` is a path
#'   and `pedigree_file` is a path; inferred otherwise).
#' @param ped_id If the pedigree file contains multiple families, which
#'   family to analyse (default: first family).
#' @param gh_path Ignored (included for API consistency); the HMM runs in
#'   pure C, not via the `gh` binary.
#'
#' @return An object of class `"gh_hmm"` (a list) with components:
#'   \describe{
#'     \item{emission}{Matrix (n_markers x n_states) of emission
#'       probabilities.}
#'     \item{forward}{Matrix (n_markers x n_states) of scaled forward
#'       probabilities.}
#'     \item{backward}{Matrix (n_markers x n_states) of scaled backward
#'       probabilities.}
#'     \item{posterior}{Matrix (n_markers x n_states) of posterior
#'       inheritance-vector probabilities.}
#'     \item{viterbi_path}{Integer vector (length n_markers) of the
#'       most-likely inheritance vector at each marker (1-indexed).}
#'     \item{log_likelihood}{Scalar log-likelihood of the data.}
#'     \item{n_bits}{Number of inheritance bits (= 2 * n_nonfounders).}
#'     \item{n_states}{Number of states (= 2^n_bits).}
#'     \item{pedigree}{The prepared pedigree data frame.}
#'     \item{markers}{Marker names.}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
#' ped   <- system.file("extdata", "linkped.pre", package = "rgenehunter")
#' hmm   <- gh_hmm(locus, ped)
#' print(hmm)
#' plot(hmm)
#'
#' # Posterior probability of each inheritance vector at marker 11
#' hmm$posterior[11, ]
#'
#' # Most likely inheritance vector path (haplotype reconstruction)
#' hmm$viterbi_path
#' }
gh_hmm <- function(locus_file, pedigree_file, n_markers = NULL,
                   ped_id = NULL, gh_path = NULL) {

  # ---- Resolve locus / map ----
  if (inherits(locus_file, "gh_map")) {
    map <- locus_file
  } else {
    map <- read_locus_file(locus_file)
  }

  n_mk <- length(map$markers)
  if (is.null(n_markers)) n_markers <- n_mk

  # ---- Resolve pedigree ----
  if (is.data.frame(pedigree_file)) {
    ped <- pedigree_file
  } else {
    ped <- read_pedigree_file(pedigree_file, n_markers = n_mk)
  }

  # Select one family
  families <- unique(ped$ped_id)
  if (is.null(ped_id)) ped_id <- families[1]
  ped <- ped[ped$ped_id == ped_id, , drop = FALSE]

  # ---- Prepare pedigree arrays ----
  prep <- prepare_pedigree(ped, n_mk)

  # ---- Build allele frequency list ----
  allele_freqs <- lapply(map$markers, function(m) m$allele_freqs)
  n_alleles <- vapply(allele_freqs, length, integer(1))

  # ---- Recombination fractions ----
  theta <- cm_to_theta(map$distances)

  # ---- Call C ----
  raw <- .Call(C_lander_green,
               prep$father, prep$mother, prep$is_founder,
               prep$founder_idx, prep$nf_bit,
               prep$geno, n_alleles, allele_freqs,
               theta)

  n_bits   <- raw$n_bits
  n_states <- 2L^n_bits
  marker_names <- vapply(map$markers, function(m) m$name, character(1))

  # Label the matrices
  rownames(raw$emission) <- marker_names
  rownames(raw$forward)  <- marker_names
  rownames(raw$backward) <- marker_names
  rownames(raw$posterior) <- marker_names

  structure(
    list(
      emission      = raw$emission,
      forward       = raw$forward,
      backward      = raw$backward,
      posterior     = raw$posterior,
      viterbi_path  = raw$viterbi_path,
      log_likelihood = raw$log_likelihood,
      scale_factors = raw$scale_factors,
      n_bits        = n_bits,
      n_states      = n_states,
      pedigree      = ped,
      markers       = marker_names,
      distances     = map$distances
    ),
    class = "gh_hmm"
  )
}


#' Prepare pedigree data for the C HMM function
#'
#' Converts a pedigree data frame into integer arrays suitable for the
#' C Lander-Green implementation.  Ensures topological order (parents
#' before children), assigns founder indices and non-founder bit
#' positions, and extracts the genotype matrix.
#'
#' @param ped Data frame with columns `ped_id`, `ind_id`, `father_id`,
#'   `mother_id`, `sex`, `affected`, and genotype columns.
#' @param n_markers Number of markers.
#'
#' @return A list with integer vectors `father`, `mother`, `is_founder`,
#'   `founder_idx`, `nf_bit`, and an integer matrix `geno`.
#' @keywords internal
prepare_pedigree <- function(ped, n_markers) {
  ids <- as.character(ped$ind_id)
  n <- nrow(ped)

  # Build parent index vectors (0-indexed, -1 for missing/founder)
  father_id <- as.character(ped$father_id)
  mother_id <- as.character(ped$mother_id)

  father_idx <- match(father_id, ids) - 1L # NA becomes NA
  mother_idx <- match(mother_id, ids) - 1L
  father_idx[is.na(father_idx)] <- -1L
  mother_idx[is.na(mother_idx)] <- -1L

  # Founders: those with father_id == "0" or not in the pedigree
  is_founder <- as.integer(father_id == "0" | is.na(match(father_id, ids)))

  # Topological sort: parents before children
  order <- integer(n)
  placed <- logical(n)
  pos <- 1L
  # Place founders first
  for (i in seq_len(n)) {
    if (is_founder[i]) {
      order[pos] <- i
      placed[i] <- TRUE
      pos <- pos + 1L
    }
  }
  # Then non-founders whose parents are placed
  changed <- TRUE
  while (changed) {
    changed <- FALSE
    for (i in seq_len(n)) {
      if (placed[i]) next
      dad <- father_idx[i] + 1L
      mom <- mother_idx[i] + 1L
      if (placed[dad] && placed[mom]) {
        order[pos] <- i
        placed[i] <- TRUE
        pos <- pos + 1L
        changed <- TRUE
      }
    }
  }
  if (pos <= n) stop("Could not topologically sort pedigree (cycles?)")

  # Reorder everything by topological order
  ped <- ped[order, , drop = FALSE]
  ids <- as.character(ped$ind_id)
  father_id <- as.character(ped$father_id)
  mother_id <- as.character(ped$mother_id)

  father_idx <- match(father_id, ids) - 1L
  mother_idx <- match(mother_id, ids) - 1L
  father_idx[is.na(father_idx)] <- -1L
  mother_idx[is.na(mother_idx)] <- -1L
  is_founder <- as.integer(father_id == "0" | is.na(match(father_id, ids)))

  # Assign founder indices and non-founder bit positions
  founder_idx <- rep(-1L, n)
  nf_bit      <- rep(-1L, n)
  fi <- 0L
  ni <- 0L
  for (i in seq_len(n)) {
    if (is_founder[i]) {
      founder_idx[i] <- fi
      fi <- fi + 1L
    } else {
      nf_bit[i] <- ni
      ni <- ni + 1L
    }
  }

  # Extract genotype matrix: n_ind x (2 * n_markers)
  geno_cols <- character()
  for (m in seq_len(n_markers)) {
    geno_cols <- c(geno_cols, paste0("marker", m, "_1"),
                   paste0("marker", m, "_2"))
  }

  existing <- intersect(geno_cols, names(ped))
  if (length(existing) == 0) {
    # Try to find genotype columns by pattern
    all_geno <- grep("^marker\\d+_[12]$", names(ped), value = TRUE)
    if (length(all_geno) > 0) {
      geno_cols <- sort(all_geno)
    }
  }

  if (length(geno_cols) > 0 && all(geno_cols %in% names(ped))) {
    geno <- as.matrix(ped[, geno_cols, drop = FALSE])
    storage.mode(geno) <- "integer"
  } else {
    # All missing
    geno <- matrix(0L, nrow = n, ncol = 2 * n_markers)
  }

  list(
    father      = as.integer(father_idx),
    mother      = as.integer(mother_idx),
    is_founder  = as.integer(is_founder),
    founder_idx = as.integer(founder_idx),
    nf_bit      = as.integer(nf_bit),
    geno        = geno
  )
}


#' Extract IBD sharing probabilities from HMM posteriors
#'
#' Computes the probability that two individuals share 0, 1, or 2
#' alleles identical-by-descent at each marker, based on the posterior
#' inheritance-vector probabilities.
#'
#' @param hmm A `gh_hmm` object.
#' @param ind1 Individual ID (character) of the first individual.
#' @param ind2 Individual ID (character) of the second individual.
#'
#' @return A data frame with columns `marker`, `ibd0`, `ibd1`, `ibd2`
#'   giving the posterior probability of sharing 0, 1, or 2 alleles IBD.
#'
#' @export
gh_ibd_states <- function(hmm, ind1, ind2) {
  ped <- hmm$pedigree
  ids <- as.character(ped$ind_id)
  father_id <- as.character(ped$father_id)
  is_founder <- (father_id == "0" | is.na(match(father_id, ids)))

  # Find the two individuals and their bit positions
  i1 <- match(as.character(ind1), ids)
  i2 <- match(as.character(ind2), ids)
  if (is.na(i1)) stop("Individual ", ind1, " not found")
  if (is.na(i2)) stop("Individual ", ind2, " not found")
  if (is_founder[i1] || is_founder[i2]) {
    stop("IBD states are defined for non-founders only")
  }

  prep <- prepare_pedigree(ped, length(hmm$markers))
  nf_bit <- prep$nf_bit

  bit1 <- nf_bit[i1]
  bit2 <- nf_bit[i2]

  n_markers <- length(hmm$markers)
  n_states  <- hmm$n_states

  ibd0 <- numeric(n_markers)
  ibd1 <- numeric(n_markers)
  ibd2 <- numeric(n_markers)

  for (m in seq_len(n_markers)) {
    for (v in seq_len(n_states)) {
      p <- hmm$posterior[m, v]
      if (p < 1e-15) next

      iv <- v - 1L # 0-indexed

      # Extract allele sources for both individuals
      # Paternal: bit 2*bit_pos, Maternal: bit 2*bit_pos + 1
      # These trace through the pedigree to founder allele slots.
      # Two individuals share IBD if their allele sources point to the
      # same founder allele slot.

      # For a proper IBD computation, we need trace_alleles.
      # Since we don't have it in R, compute from the inheritance vector
      # directly using the pedigree structure.
      # This is a simplified version that works for sib pairs
      # (individuals with the same parents).

      # Extract the 2 bits for each individual
      pat1 <- bitwAnd(bitwShiftR(iv, 2L * bit1), 1L)
      mat1 <- bitwAnd(bitwShiftR(iv, 2L * bit1 + 1L), 1L)
      pat2 <- bitwAnd(bitwShiftR(iv, 2L * bit2), 1L)
      mat2 <- bitwAnd(bitwShiftR(iv, 2L * bit2 + 1L), 1L)

      # For siblings: same parents, so IBD sharing depends on
      # whether they inherited the same parental alleles
      shared <- (pat1 == pat2) + (mat1 == mat2)

      if (shared == 0) ibd0[m] <- ibd0[m] + p
      else if (shared == 1) ibd1[m] <- ibd1[m] + p
      else ibd2[m] <- ibd2[m] + p
    }
  }

  data.frame(
    marker = hmm$markers,
    ibd0 = ibd0,
    ibd1 = ibd1,
    ibd2 = ibd2,
    stringsAsFactors = FALSE
  )
}


#' Decode inheritance vector into haplotype assignments
#'
#' Given an inheritance vector (as from the Viterbi path), determine
#' which founder allele each individual inherited at each marker.
#'
#' @param hmm A `gh_hmm` object.
#' @param marker Index of the marker (1-indexed).
#' @param iv Inheritance vector (1-indexed as in `viterbi_path`).
#'   If `NULL`, uses the Viterbi path at the given marker.
#'
#' @return A data frame with columns `ind_id`, `paternal_source`,
#'   `maternal_source` identifying which founder allele slot each
#'   individual's two alleles descend from.
#'
#' @export
gh_decode_iv <- function(hmm, marker = 1, iv = NULL) {
  if (is.null(iv)) iv <- hmm$viterbi_path[marker]

  ped <- hmm$pedigree
  ids <- as.character(ped$ind_id)
  father_id <- as.character(ped$father_id)
  mother_id <- as.character(ped$mother_id)
  is_founder <- (father_id == "0" | is.na(match(father_id, ids)))

  prep <- prepare_pedigree(ped, length(hmm$markers))

  iv0 <- iv - 1L # 0-indexed

  n <- nrow(ped)
  source_pat <- integer(n)
  source_mat <- integer(n)

  for (i in seq_len(n)) {
    if (prep$is_founder[i]) {
      source_pat[i] <- prep$founder_idx[i] * 2L
      source_mat[i] <- prep$founder_idx[i] * 2L + 1L
    } else {
      bit <- prep$nf_bit[i]
      pat_choice <- bitwAnd(bitwShiftR(iv0, 2L * bit), 1L)
      mat_choice <- bitwAnd(bitwShiftR(iv0, 2L * bit + 1L), 1L)
      dad <- prep$father[i] + 1L # back to 1-indexed
      mom <- prep$mother[i] + 1L
      source_pat[i] <- if (pat_choice) source_mat[dad] else source_pat[dad]
      source_mat[i] <- if (mat_choice) source_mat[mom] else source_pat[mom]
    }
  }

  # Label founder allele slots
  founders <- ids[as.logical(prep$is_founder)]
  slot_labels <- paste0(
    rep(founders, each = 2), c("_pat", "_mat")
  )

  data.frame(
    ind_id = ids,
    paternal_source = slot_labels[source_pat + 1L],
    maternal_source = slot_labels[source_mat + 1L],
    stringsAsFactors = FALSE
  )
}


#' Compute per-individual genotype probabilities from HMM posteriors
#'
#' For a given non-founder individual, sums over inheritance vectors
#' weighted by posterior probability to compute the probability of each
#' allele-source pair and, where possible, the actual alleles carried.
#'
#' @param hmm A `gh_hmm` object.
#' @param individual Character ID of the individual.
#'
#' @return A list with components:
#'   \describe{
#'     \item{markers}{Character vector of marker names.}
#'     \item{source_probs}{List of named numeric vectors (one per marker).
#'       Names are `"source_pat/source_mat"` founder allele slot labels;
#'       values are posterior probabilities.}
#'     \item{allele_probs}{List of named numeric vectors (one per marker).
#'       Names are `"a_pat/a_mat"` observed allele pairs; values are
#'       posterior probabilities.  Empty if alleles cannot be resolved
#'       (e.g., ungenotyped founders).}
#'   }
#'
#' @export
gh_genotype_probs <- function(hmm, individual) {
  ped <- hmm$pedigree
  ids <- as.character(ped$ind_id)
  n_markers <- length(hmm$markers)

  prep <- prepare_pedigree(ped, n_markers)
  idx <- match(as.character(individual), ids)
  if (is.na(idx)) stop("Individual ", individual, " not found")
  if (prep$is_founder[idx]) stop("Genotype probs are for non-founders only")

  n_ind <- length(prep$father)
  n_states <- hmm$n_states
  geno <- prep$geno

  # Founder allele slot labels
  founder_ids <- ids[prep$is_founder == 1]
  slot_labels <- paste0(rep(founder_ids, each = 2), c("_pat", "_mat"))

  source_probs <- vector("list", n_markers)
  allele_probs <- vector("list", n_markers)
  names(source_probs) <- hmm$markers
  names(allele_probs) <- hmm$markers

  for (m in seq_len(n_markers)) {
    sp <- list()
    ap <- list()
    for (v in seq_len(n_states)) {
      p <- hmm$posterior[m, v]
      if (p < 1e-15) next

      iv <- v - 1L
      src_p <- integer(n_ind)
      src_m <- integer(n_ind)
      for (i in seq_len(n_ind)) {
        if (prep$is_founder[i]) {
          src_p[i] <- prep$founder_idx[i] * 2L
          src_m[i] <- prep$founder_idx[i] * 2L + 1L
        } else {
          bit <- prep$nf_bit[i]
          pc <- bitwAnd(bitwShiftR(iv, 2L * bit), 1L)
          mc <- bitwAnd(bitwShiftR(iv, 2L * bit + 1L), 1L)
          dad <- prep$father[i] + 1L
          mom <- prep$mother[i] + 1L
          src_p[i] <- if (pc) src_m[dad] else src_p[dad]
          src_m[i] <- if (mc) src_m[mom] else src_p[mom]
        }
      }

      s_pat <- src_p[idx]
      s_mat <- src_m[idx]
      sk <- paste0(slot_labels[s_pat + 1L], "/", slot_labels[s_mat + 1L])
      sp[[sk]] <- (sp[[sk]] %||% 0) + p

      # Resolve alleles from any genotyped individual
      allele_p <- 0L; allele_m <- 0L
      for (i in seq_len(n_ind)) {
        a1 <- geno[i, 2 * (m - 1) + 1]
        a2 <- geno[i, 2 * (m - 1) + 2]
        if (a1 == 0 || a2 == 0) next
        if (src_p[i] == s_pat && allele_p == 0L) allele_p <- a1
        if (src_m[i] == s_pat && allele_p == 0L) allele_p <- a2
        if (src_p[i] == s_mat && allele_m == 0L) allele_m <- a1
        if (src_m[i] == s_mat && allele_m == 0L) allele_m <- a2
        if (allele_p > 0 && allele_m > 0) break
      }

      if (allele_p > 0 && allele_m > 0) {
        ak <- paste0(allele_p, "/", allele_m)
        ap[[ak]] <- (ap[[ak]] %||% 0) + p
      }
    }
    source_probs[[m]] <- unlist(sp)
    allele_probs[[m]] <- if (length(ap) > 0) unlist(ap) else numeric(0)
  }

  list(
    markers = hmm$markers,
    source_probs = source_probs,
    allele_probs = allele_probs
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x


#' Print method for GeneHunter HMM results
#'
#' @param x A `gh_hmm` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.gh_hmm <- function(x, ...) {
  cat("Lander-Green HMM (rgenehunter)\n")
  cat(paste(rep("-", 40), collapse = ""), "\n")
  cat(sprintf("  Individuals: %d (%d founders, %d non-founders)\n",
              nrow(x$pedigree),
              nrow(x$pedigree) - x$n_bits / 2,
              x$n_bits / 2))
  cat(sprintf("  Inheritance bits: %d\n", x$n_bits))
  cat(sprintf("  States: %d\n", x$n_states))
  cat(sprintf("  Markers: %d\n", length(x$markers)))
  cat(sprintf("  Log-likelihood: %.4f\n", x$log_likelihood))

  # Viterbi path summary
  cat(sprintf("  Viterbi path: %s\n",
              paste(x$viterbi_path[seq_len(min(6, length(x$viterbi_path)))],
                    collapse = " -> ")))
  if (length(x$viterbi_path) > 6) cat("    ...\n")
  invisible(x)
}


#' Summary method for GeneHunter HMM results
#'
#' @param object A `gh_hmm` object.
#' @param ... Ignored.
#' @return The object, invisibly.
#' @export
summary.gh_hmm <- function(object, ...) {
  print.gh_hmm(object, ...)

  cat("\nPer-marker effective number of states (entropy-based):\n")
  for (m in seq_along(object$markers)) {
    p <- object$posterior[m, ]
    p <- p[p > 0]
    eff <- exp(-sum(p * log(p)))
    cat(sprintf("  %s: %.1f / %d\n", object$markers[m], eff, object$n_states))
  }
  invisible(object)
}


#' Plot HMM posterior probabilities
#'
#' Visualises the posterior inheritance-vector probabilities across
#' markers.  The default panel shows the entropy (effective number of
#' states) at each marker, indicating how much the genotype data
#' constrains the inheritance pattern.
#'
#' @param x A `gh_hmm` object.
#' @param what One of `"entropy"` (default), `"top_states"`, or
#'   `"emission_sparsity"`.
#' @param n_top For `what = "top_states"`, how many top-probability
#'   states to show (default 5).
#' @param ... Additional graphical parameters.
#'
#' @return `NULL`, invisibly.
#' @export
plot.gh_hmm <- function(x, what = c("entropy", "top_states",
                                     "emission_sparsity"),
                        n_top = 5, ...) {
  what <- match.arg(what)
  n_markers <- length(x$markers)

  if (what == "entropy") {
    eff <- numeric(n_markers)
    for (m in seq_len(n_markers)) {
      p <- x$posterior[m, ]
      p <- p[p > 0]
      eff[m] <- exp(-sum(p * log(p)))
    }
    graphics::barplot(eff, names.arg = x$markers, las = 2,
            main = "Effective states (posterior entropy)",
            ylab = "Effective # of states",
            col = "steelblue", cex.names = 0.7, ...)
    graphics::abline(h = x$n_states, lty = 2, col = "red")

  } else if (what == "top_states") {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par))
    graphics::par(mar = c(5, 4, 3, 1))

    top_mat <- matrix(0, nrow = n_top, ncol = n_markers)
    for (m in seq_len(n_markers)) {
      p <- x$posterior[m, ]
      top_idx <- order(p, decreasing = TRUE)[seq_len(n_top)]
      top_mat[, m] <- p[top_idx]
    }
    cols <- grDevices::heat.colors(n_top, rev = TRUE)
    graphics::barplot(top_mat, names.arg = x$markers, las = 2,
            main = sprintf("Top %d state probabilities", n_top),
            ylab = "Cumulative probability", col = cols,
            cex.names = 0.7, ...)

  } else {
    # emission_sparsity: fraction of states with non-zero emission
    sparsity <- numeric(n_markers)
    for (m in seq_len(n_markers)) {
      sparsity[m] <- sum(x$emission[m, ] > 0) / x$n_states
    }
    graphics::barplot(sparsity, names.arg = x$markers, las = 2,
            main = "Emission sparsity (fraction of legal states)",
            ylab = "Fraction non-zero",
            col = "darkorange", cex.names = 0.7, ...)
  }

  invisible(NULL)
}
