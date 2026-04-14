#' Transmission Disequilibrium Test (TDT)
#'
#' Performs single-locus and multi-locus transmission disequilibrium testing
#' using GeneHunter's TDT implementation.  The TDT tests for linkage
#' disequilibrium between a marker and a disease locus by comparing the
#' number of times a specific allele is transmitted versus not transmitted
#' from heterozygous parents to affected offspring.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map]
#'   object.
#' @param pedigree_file Path to a LINKAGE-format pedigree file, or a data
#'   frame.
#' @param n_loci Number of loci for multi-locus TDT haplotype analysis.
#'   1 (default) runs single-locus TDT; 2--5 run multi-locus TDT.
#' @param permutations Number of permutations for significance testing.
#'   If `NULL` (default), no permutation test is run.
#' @param skip_ambiguous Logical; if `TRUE`, exclude transmissions with
#'   ambiguous parental haplotype phase (conservative test; default `FALSE`).
#' @param gh_path Path to GeneHunter binary.
#'
#' @return An object of class `"gh_tdt"` containing:
#'   \describe{
#'     \item{results}{Data frame of TDT results per marker per allele.}
#'     \item{permutation_p}{Permutation-based p-value (if permutations
#'       were requested).}
#'     \item{raw_output}{Character vector of raw GeneHunter output.}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
#' ped <- system.file("extdata", "linkped.pre", package = "rgenehunter")
#' res <- gh_tdt(locus, ped)
#' print(res)
#' }
gh_tdt <- function(locus_file,
                   pedigree_file,
                   n_loci = 1,
                   permutations = NULL,
                   skip_ambiguous = FALSE,
                   one_parent = FALSE,
                   quantitative = FALSE,
                   gh_path = NULL) {

  if (n_loci < 1 || n_loci > 5) {
    stop("n_loci must be between 1 and 5", call. = FALSE)
  }

  workdir <- tempfile("gh_tdt_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  if (inherits(locus_file, "gh_map")) {
    lf <- file.path(workdir, "loci.dat")
    write_locus_file(locus_file, lf)
  } else {
    lf <- normalizePath(locus_file, mustWork = TRUE)
  }

  if (is.data.frame(pedigree_file)) {
    pf <- file.path(workdir, "ped.pre")
    write_pedigree_file(pedigree_file, pf)
  } else {
    pf <- normalizePath(pedigree_file, mustWork = TRUE)
  }

  cmds <- character()
  cmds <- c(cmds, sprintf("load markers %s", lf))

  if (skip_ambiguous) cmds <- c(cmds, "dhskip on")
  if (one_parent)     cmds <- c(cmds, "one parent tdt on")
  if (quantitative)   cmds <- c(cmds, "qtdt on")

  # Run TDT - loads pedigree data
  cmds <- c(cmds, sprintf("tdt %s", pf))

  # Multi-locus TDT
  if (n_loci >= 2) cmds <- c(cmds, "tdt2")
  if (n_loci >= 3) cmds <- c(cmds, "tdt3")
  if (n_loci >= 4) cmds <- c(cmds, "tdt4")
  if (n_loci >= 5) cmds <- c(cmds, "tdt5")

  # Permutation test
  if (!is.null(permutations) && permutations > 0) {
    perm_cmd <- if (n_loci >= 2) "perm2" else "perm1"
    cmds <- c(cmds, sprintf("%s %d", perm_cmd, as.integer(permutations)))
  }

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  results <- parse_tdt_output(out)

  # Parse permutation result if present
  perm_p <- NULL
  perm_lines <- grep("simulations had higher max", out, value = TRUE)
  if (length(perm_lines) > 0) {
    m <- regmatches(perm_lines[1],
                     regexpr("(\\d+) of (\\d+)", perm_lines[1]))
    if (length(m) > 0) {
      parts <- as.numeric(strsplit(m, " of ")[[1]])
      perm_p <- parts[1] / parts[2]
    }
  }

  structure(
    list(
      results = results,
      permutation_p = perm_p,
      n_loci = n_loci,
      raw_output = out
    ),
    class = "gh_tdt"
  )
}


#' Print method for GeneHunter TDT results
#'
#' @param x A `gh_tdt` object.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#' @export
print.gh_tdt <- function(x, ...) {
  cat(sprintf("GeneHunter TDT Analysis (%d-locus)\n",
              x$n_loci))
  cat(paste(rep("-", 40), collapse = ""), "\n")

  if (nrow(x$results) > 0) {
    print(x$results, row.names = FALSE)
  } else {
    cat("No transmissions observed.\n")
  }

  if (!is.null(x$permutation_p)) {
    cat(sprintf("\nPermutation p-value: %.4f\n", x$permutation_p))
  }

  invisible(x)
}


#' P-excess test for linkage disequilibrium
#'
#' Computes the p-excess statistic for 1-, 2-, or 3-locus haplotypes,
#' measuring excess transmission of specific alleles/haplotypes from
#' heterozygous parents to affected offspring.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map]
#'   object.
#' @param pedigree_file Path to a LINKAGE-format pedigree file, or a
#'   data frame.
#' @param n_loci Number of loci for haplotype analysis (1, 2, or 3).
#' @param gh_path Path to GeneHunter binary.
#'
#' @return A list with `raw_output` and `n_loci`.
#' @export
gh_pexcess <- function(locus_file, pedigree_file, n_loci = 1,
                       gh_path = NULL) {
  if (n_loci < 1 || n_loci > 3)
    stop("n_loci must be 1, 2, or 3", call. = FALSE)

  workdir <- tempfile("gh_pex_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  if (inherits(locus_file, "gh_map")) {
    lf <- file.path(workdir, "loci.dat")
    write_locus_file(locus_file, lf)
  } else {
    lf <- normalizePath(locus_file, mustWork = TRUE)
  }

  if (is.data.frame(pedigree_file)) {
    pf <- file.path(workdir, "ped.pre")
    write_pedigree_file(pedigree_file, pf)
  } else {
    pf <- normalizePath(pedigree_file, mustWork = TRUE)
  }

  cmds <- c(sprintf("load markers %s", lf), sprintf("tdt %s", pf))
  cmds <- c(cmds, sprintf("pexcess%d", n_loci))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  list(raw_output = out, n_loci = n_loci)
}


#' Haplotype reconstruction
#'
#' Runs a multipoint scan with haplotype reconstruction enabled and
#' returns the reconstructed haplotypes from the `haplo.dump` file.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map].
#' @param pedigree_file Path to a LINKAGE-format pedigree file, or a
#'   data frame.
#' @param method Either `"viterbi"` (default) or `"maxprob"`.
#' @param map_function Mapping function: `"kosambi"` or `"haldane"`.
#' @param gh_path Path to GeneHunter binary.
#'
#' @return A list with `raw_haplotypes` (character vector from haplo.dump)
#'   and `raw_output`.
#' @export
gh_haplotypes <- function(locus_file, pedigree_file,
                          method = c("viterbi", "maxprob"),
                          map_function = c("kosambi", "haldane"),
                          gh_path = NULL) {
  method <- match.arg(method)
  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_haplo_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  if (inherits(locus_file, "gh_map")) {
    lf <- file.path(workdir, "loci.dat")
    write_locus_file(locus_file, lf)
  } else {
    lf <- normalizePath(locus_file, mustWork = TRUE)
  }

  if (is.data.frame(pedigree_file)) {
    pf <- file.path(workdir, "ped.pre")
    write_pedigree_file(pedigree_file, pf)
  } else {
    pf <- normalizePath(pedigree_file, mustWork = TRUE)
  }

  cmds <- c(sprintf("load markers %s", lf))
  if (map_function == "haldane") cmds <- c(cmds, "map function haldane")
  cmds <- c(cmds, "haplotype on")
  if (method == "maxprob") cmds <- c(cmds, "haplotype method maxprob")
  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))
  cmds <- c(cmds, "total stat")

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  haplo_file <- file.path(workdir, "haplo.dump")
  raw_haplo <- if (file.exists(haplo_file)) readLines(haplo_file) else character()

  list(raw_haplotypes = raw_haplo, raw_output = out)
}
