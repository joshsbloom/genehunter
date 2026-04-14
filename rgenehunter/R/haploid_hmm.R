#' Haploid progeny HMM for haplotype reconstruction
#'
#' Fits a 2-state Hidden Markov Model to genotype data from haploid
#' progeny of a diploid parent (e.g., yeast spores, plant gametes,
#' recombinant inbred lines).  Each progeny independently carries one
#' of the two parental haplotypes at each marker, switching between
#' them at recombination breakpoints.
#'
#' @section Model:
#' For each progeny independently:
#' \itemize{
#'   \item **States**: haplotype A or B (the two parental haplotypes).
#'   \item **Transition**: between adjacent markers, switch haplotype
#'     with probability \eqn{\theta}{theta} (recombination fraction).
#'   \item **Emission**: observed allele matches the carried haplotype
#'     with probability \eqn{1 - \varepsilon}{1 - error_rate}.
#' }
#'
#' @section EM algorithm:
#' When `estimate_theta = TRUE` or `phase_known = FALSE`, the function
#' runs an Expectation-Maximisation loop:
#' \enumerate{
#'   \item **E-step**: run forward-backward on all progeny with current
#'     parameters.
#'   \item **M-step**: update recombination fractions from expected
#'     crossover counts; update parental phase at heterozygous markers
#'     from expected haplotype assignments.
#'   \item Repeat until log-likelihood converges.
#' }
#'
#' @param progeny Integer matrix (N progeny x M markers) of observed
#'   alleles.  Alleles are coded as positive integers (1, 2, ...);
#'   0 or `NA` indicates missing data.
#' @param parent_geno Integer matrix (1 x 2M) or (2 x M) of parental
#'   genotypes.  If 2 x M, row 1 = haplotype A, row 2 = haplotype B
#'   (phase known).
#'   If 1 x 2M, columns are allele pairs (unphased): `a1, a2, a1, a2, ...`
#'   If `NULL`, parental genotypes are inferred from progeny data.
#' @param phase_known Logical.  If `TRUE`, `parent_geno` is treated as
#'   phased (2 x M).  If `FALSE` (default), phase is estimated via EM.
#' @param theta Initial recombination fractions (numeric vector of length
#'   M-1).  If `NULL`, initialised to 0.01.
#' @param error_rate Genotyping error probability (default 0.001).
#' @param estimate_theta Logical; if `TRUE` (default), estimate
#'   recombination fractions via EM.
#' @param max_iter Maximum EM iterations (default 200).
#' @param tol Convergence tolerance on log-likelihood (default 1e-6).
#' @param positions Optional numeric vector of marker positions (e.g., in
#'   bp or cM) for plotting.
#' @param marker_names Optional character vector of marker names.
#'
#' @return An object of class `"gh_haploid_hmm"` containing:
#'   \describe{
#'     \item{posterior_a}{Matrix (N x M) of posterior P(haplotype A) per
#'       progeny per marker.}
#'     \item{viterbi}{Integer matrix (N x M), 1 = haplotype A,
#'       2 = haplotype B.}
#'     \item{crossover_prob}{Matrix (N x (M-1)) of posterior crossover
#'       probabilities between adjacent markers.}
#'     \item{log_lik}{Numeric vector (length N) of per-progeny
#'       log-likelihoods.}
#'     \item{theta}{Estimated recombination fractions (length M-1).}
#'     \item{hap_a, hap_b}{Estimated/provided parental haplotypes.}
#'     \item{crossover_map}{Data frame summarising crossover counts
#'       per interval.}
#'     \item{n_progeny, n_markers}{Dimensions.}
#'     \item{converged}{Logical: did EM converge?}
#'     \item{n_iter}{Number of EM iterations run.}
#'     \item{ll_trace}{Log-likelihood at each EM iteration.}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' # Simulate a cross
#' sim <- gh_simulate_cross(n_progeny = 200, n_markers = 50, theta = 0.02)
#' res <- gh_haploid_hmm(sim$progeny, sim$parent_geno, phase_known = FALSE)
#' plot(res)
#' summary(res)
#' }
gh_haploid_hmm <- function(progeny,
                           parent_geno = NULL,
                           phase_known = FALSE,
                           theta = NULL,
                           error_rate = 0.001,
                           estimate_theta = TRUE,
                           max_iter = 200,
                           tol = 1e-6,
                           positions = NULL,
                           marker_names = NULL) {

  progeny <- as.matrix(progeny)
  progeny[is.na(progeny)] <- 0L
  storage.mode(progeny) <- "integer"
  N <- nrow(progeny)
  M <- ncol(progeny)

  if (is.null(marker_names)) marker_names <- paste0("m", seq_len(M))
  colnames(progeny) <- marker_names

  # ---- Initialise parental haplotypes ----
  if (is.null(parent_geno)) {
    # Infer alleles from progeny: two most common at each marker
    hap_a <- integer(M)
    hap_b <- integer(M)
    for (m in seq_len(M)) {
      obs <- progeny[, m]
      obs <- obs[obs > 0]
      if (length(obs) == 0) { hap_a[m] <- 1L; hap_b[m] <- 2L; next }
      tab <- sort(table(obs), decreasing = TRUE)
      alleles <- as.integer(names(tab))
      hap_a[m] <- alleles[1]
      hap_b[m] <- if (length(alleles) >= 2) alleles[2] else alleles[1]
    }
    # Initial phase: use pairwise LD between adjacent markers
    # For each marker, decide if allele assignment should flip relative
    # to the previous marker by counting co-occurrences
    for (m in 2:M) {
      if (hap_a[m] == hap_b[m] || hap_a[m - 1] == hap_b[m - 1]) next
      # Count: how often does hap_a[m-1] co-occur with hap_a[m]?
      obs_prev <- progeny[, m - 1]
      obs_curr <- progeny[, m]
      both <- obs_prev > 0 & obs_curr > 0
      n_aa <- sum(obs_prev[both] == hap_a[m - 1] & obs_curr[both] == hap_a[m])
      n_ab <- sum(obs_prev[both] == hap_a[m - 1] & obs_curr[both] == hap_b[m])
      if (n_ab > n_aa) {
        tmp <- hap_a[m]; hap_a[m] <- hap_b[m]; hap_b[m] <- tmp
      }
    }
    phase_known <- FALSE
  } else if (phase_known && is.matrix(parent_geno) && nrow(parent_geno) == 2) {
    hap_a <- as.integer(parent_geno[1, ])
    hap_b <- as.integer(parent_geno[2, ])
  } else {
    # Unphased: extract allele pairs
    pg <- as.integer(parent_geno)
    if (length(pg) == 2 * M) {
      hap_a <- pg[seq(1, 2 * M, by = 2)]
      hap_b <- pg[seq(2, 2 * M, by = 2)]
    } else if (length(pg) == M) {
      # Single vector -- assume homozygous or pre-phased hap A
      hap_a <- pg
      hap_b <- pg
      phase_known <- TRUE
    } else {
      stop("parent_geno must be a 2 x M matrix (phased) or vector of length 2*M (unphased)")
    }
    if (!phase_known) {
      # Initial phase: arbitrary ordering
    }
  }

  # ---- Initialise theta ----
  if (is.null(theta)) theta <- rep(0.01, M - 1)
  theta <- as.numeric(theta)
  if (length(theta) != M - 1) stop("theta must have length n_markers - 1")

  # ---- EM loop ----
  need_em <- estimate_theta || !phase_known
  ll_trace <- numeric()
  converged <- TRUE
  n_iter <- 0L

  if (need_em) {
    prev_ll <- -Inf
    for (iter in seq_len(max_iter)) {
      n_iter <- iter

      # E-step
      raw <- .Call(C_haploid_hmm, hap_a, hap_b, progeny, theta,
                   as.numeric(error_rate))
      total_ll <- sum(raw$log_lik)
      ll_trace <- c(ll_trace, total_ll)

      if (total_ll - prev_ll < tol && iter > 1) break
      if (iter == max_iter) converged <- FALSE
      prev_ll <- total_ll

      # M-step: update theta
      if (estimate_theta) {
        for (m in seq_len(M - 1)) {
          theta[m] <- mean(raw$crossover_prob[, m])
        }
        # Clamp
        theta <- pmax(pmin(theta, 0.5), 1e-6)
      }

      # M-step: re-phase heterozygous markers using progeny assignments.
      # For each progeny, use the Viterbi path to assign it to hap A/B.
      # Then at each marker, the allele carried by hap-A progeny defines
      # the A-haplotype.
      if (!phase_known) {
        vit <- raw$viterbi  # N x M, 1 = hap A, 2 = hap B
        for (m in seq_len(M)) {
          a1 <- hap_a[m]; a2 <- hap_b[m]
          if (a1 == a2) next

          obs_m <- progeny[, m]
          on_a <- vit[, m] == 1L & obs_m > 0L
          on_b <- vit[, m] == 2L & obs_m > 0L

          # Count how many A-assigned progeny carry allele a1 vs a2
          n_a_a1 <- sum(obs_m[on_a] == a1)
          n_a_a2 <- sum(obs_m[on_a] == a2)
          n_b_a1 <- sum(obs_m[on_b] == a1)
          n_b_a2 <- sum(obs_m[on_b] == a2)

          # Score: current phase = A carries a1
          score_curr <- n_a_a1 + n_b_a2
          score_flip <- n_a_a2 + n_b_a1

          if (score_flip > score_curr) {
            hap_a[m] <- a2
            hap_b[m] <- a1
          }
        }
      }
    }
  }

  # Final run with converged parameters
  raw <- .Call(C_haploid_hmm, hap_a, hap_b, progeny, theta,
               as.numeric(error_rate))

  if (!need_em) {
    ll_trace <- sum(raw$log_lik)
  }

  # ---- Build crossover map ----
  expected_xo <- colMeans(raw$crossover_prob)
  viterbi_xo <- rowMeans(abs(diff(t(raw$viterbi))) > 0)

  if (!is.null(positions) && length(positions) == M) {
    interval_size <- diff(positions)
    cm_rate <- expected_xo / interval_size * 100  # crossovers per 100 units
  } else {
    interval_size <- rep(NA_real_, M - 1)
    cm_rate <- rep(NA_real_, M - 1)
  }

  crossover_map <- data.frame(
    left_marker  = marker_names[-M],
    right_marker = marker_names[-1],
    theta        = theta,
    expected_crossovers = expected_xo * N,
    crossover_rate = expected_xo,
    viterbi_rate = viterbi_xo,
    interval_size = interval_size,
    cm_per_unit  = cm_rate,
    stringsAsFactors = FALSE
  )

  colnames(raw$posterior_a) <- marker_names
  colnames(raw$viterbi) <- marker_names

  structure(
    list(
      posterior_a    = raw$posterior_a,
      viterbi        = raw$viterbi,
      crossover_prob = raw$crossover_prob,
      log_lik        = raw$log_lik,
      theta          = theta,
      hap_a          = hap_a,
      hap_b          = hap_b,
      crossover_map  = crossover_map,
      n_progeny      = N,
      n_markers      = M,
      positions      = positions,
      marker_names   = marker_names,
      error_rate     = error_rate,
      converged      = converged,
      n_iter         = n_iter,
      ll_trace       = ll_trace
    ),
    class = "gh_haploid_hmm"
  )
}


#' Simulate a haploid cross
#'
#' Generates simulated genotype data from haploid progeny of a diploid
#' parent, useful for testing [gh_haploid_hmm()].
#'
#' @param n_progeny Number of haploid progeny.
#' @param n_markers Number of markers.
#' @param n_alleles Number of alleles per marker (default 2).
#' @param theta Recombination fraction between adjacent markers
#'   (scalar or vector of length `n_markers - 1`; default 0.02).
#' @param error_rate Genotyping error rate (default 0).
#' @param missing_rate Fraction of missing data (default 0).
#'
#' @return A list with components:
#'   \describe{
#'     \item{progeny}{Integer matrix (n_progeny x n_markers).}
#'     \item{parent_geno}{Integer matrix (2 x n_markers), phased.}
#'     \item{true_haplotypes}{Integer matrix (n_progeny x n_markers),
#'       1 = hap A, 2 = hap B.}
#'     \item{true_theta}{Recombination fractions used.}
#'     \item{crossover_count}{Integer vector: number of crossovers per
#'       progeny.}
#'   }
#'
#' @export
gh_simulate_cross <- function(n_progeny, n_markers, n_alleles = 2,
                              theta = 0.02, error_rate = 0,
                              missing_rate = 0) {
  if (length(theta) == 1) theta <- rep(theta, n_markers - 1)

  # Generate parental haplotypes
  hap_a <- sample.int(n_alleles, n_markers, replace = TRUE)
  hap_b <- integer(n_markers)
  for (m in seq_len(n_markers)) {
    others <- setdiff(seq_len(n_alleles), hap_a[m])
    hap_b[m] <- if (length(others) > 0) sample(others, 1) else hap_a[m]
  }

  parent_geno <- rbind(hap_a, hap_b)

  # Generate progeny
  true_hap <- matrix(0L, n_progeny, n_markers)
  progeny  <- matrix(0L, n_progeny, n_markers)

  for (i in seq_len(n_progeny)) {
    state <- sample(1:2, 1)  # start on hap A or B
    true_hap[i, 1] <- state
    for (m in 2:n_markers) {
      if (stats::runif(1) < theta[m - 1]) state <- 3L - state  # flip
      true_hap[i, m] <- state
    }
    # Observed alleles
    for (m in seq_len(n_markers)) {
      if (stats::runif(1) < missing_rate) {
        progeny[i, m] <- 0L
      } else if (stats::runif(1) < error_rate) {
        progeny[i, m] <- sample.int(n_alleles, 1)
      } else {
        progeny[i, m] <- if (true_hap[i, m] == 1) hap_a[m] else hap_b[m]
      }
    }
  }

  xo_count <- rowSums(abs(diff(t(true_hap))) > 0)

  list(
    progeny         = progeny,
    parent_geno     = parent_geno,
    true_haplotypes = true_hap,
    true_theta      = theta,
    crossover_count = xo_count
  )
}


#' Print method for haploid HMM results
#'
#' @param x A `gh_haploid_hmm` object.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.gh_haploid_hmm <- function(x, ...) {
  cat("Haploid Progeny HMM (rgenehunter)\n")
  cat(paste(rep("-", 42), collapse = ""), "\n")
  cat(sprintf("  Progeny: %d\n", x$n_progeny))
  cat(sprintf("  Markers: %d\n", x$n_markers))
  cat(sprintf("  Error rate: %.4f\n", x$error_rate))
  cat(sprintf("  Total log-likelihood: %.2f\n", sum(x$log_lik)))
  if (x$n_iter > 0) {
    cat(sprintf("  EM iterations: %d (%s)\n", x$n_iter,
                if (x$converged) "converged" else "NOT converged"))
  }
  cat(sprintf("  Mean theta: %.4f (range %.4f - %.4f)\n",
              mean(x$theta), min(x$theta), max(x$theta)))

  # Crossover summary
  total_xo <- sum(x$crossover_map$expected_crossovers)
  mean_xo <- total_xo / x$n_progeny
  cat(sprintf("  Total expected crossovers: %.1f (%.2f per progeny)\n",
              total_xo, mean_xo))

  # Viterbi accuracy hint
  n_het <- sum(x$hap_a != x$hap_b)
  cat(sprintf("  Informative markers: %d / %d\n", n_het, x$n_markers))
  invisible(x)
}


#' Summary method for haploid HMM results
#'
#' @param object A `gh_haploid_hmm` object.
#' @param ... Ignored.
#' @return The crossover map, invisibly.
#' @export
summary.gh_haploid_hmm <- function(object, ...) {
  print(object, ...)
  cat("\nCrossover map:\n")
  print(object$crossover_map, row.names = FALSE)
  invisible(object$crossover_map)
}


#' Plot haploid HMM results
#'
#' @param x A `gh_haploid_hmm` object.
#' @param what One of `"haplotypes"` (default), `"crossover_map"`,
#'   `"theta"`, or `"ll_trace"`.
#' @param progeny_idx Integer vector of progeny indices to display
#'   for `what = "haplotypes"` (default: first 20).
#' @param ... Additional graphical parameters.
#'
#' @return `NULL`, invisibly.
#' @export
plot.gh_haploid_hmm <- function(x,
                                what = c("haplotypes", "crossover_map",
                                         "theta", "ll_trace"),
                                progeny_idx = NULL,
                                ...) {
  what <- match.arg(what)

  if (what == "haplotypes") {
    n_show <- min(x$n_progeny, 40)
    if (is.null(progeny_idx)) progeny_idx <- seq_len(n_show)
    mat <- x$viterbi[progeny_idx, , drop = FALSE]
    cols <- c("steelblue", "firebrick")
    graphics::image(
      x = seq_len(x$n_markers),
      y = seq_along(progeny_idx),
      z = t(mat),
      col = cols,
      xlab = "Marker", ylab = "Progeny",
      main = "Haplotype assignments (blue = A, red = B)",
      axes = FALSE, ...
    )
    graphics::axis(1, at = seq(1, x$n_markers, length.out = min(x$n_markers, 20)),
         labels = x$marker_names[seq(1, x$n_markers, length.out = min(x$n_markers, 20))],
         las = 2, cex.axis = 0.6)
    graphics::axis(2, at = seq_along(progeny_idx),
         labels = progeny_idx, las = 1, cex.axis = 0.6)

  } else if (what == "crossover_map") {
    xo <- x$crossover_map$crossover_rate
    graphics::barplot(xo, names.arg = paste0(x$crossover_map$left_marker, "-",
                                   x$crossover_map$right_marker),
            main = "Crossover rate per interval",
            ylab = "Rate", col = "darkorange",
            las = 2, cex.names = 0.5, ...)
    graphics::abline(h = mean(xo), col = "red", lty = 2)

  } else if (what == "theta") {
    graphics::plot(seq_along(x$theta), x$theta, type = "b", pch = 19,
         xlab = "Interval", ylab = expression(theta),
         main = "Estimated recombination fractions", ...)
    graphics::abline(h = mean(x$theta), col = "red", lty = 2)

  } else if (what == "ll_trace") {
    if (length(x$ll_trace) < 2) {
      message("No EM iterations to plot.")
      return(invisible(NULL))
    }
    graphics::plot(seq_along(x$ll_trace), x$ll_trace, type = "b", pch = 19,
         xlab = "EM iteration", ylab = "Log-likelihood",
         main = "EM convergence", ...)
  }

  invisible(NULL)
}
