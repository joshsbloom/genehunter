#' Run a multipoint linkage scan
#'
#' Performs multipoint parametric (LOD) and/or non-parametric (NPL) linkage
#' analysis across a genetic map using GeneHunter.
#'
#' @param locus_file Path to a LINKAGE-format locus (parameter) file, **or**
#'   a [gh_map] object (which will be written to a temporary file).
#' @param pedigree_file Path to a LINKAGE-format pedigree file, **or** a
#'   data frame suitable for [write_pedigree_file()].
#' @param analysis One of `"both"` (default), `"npl"`, or `"lod"`.
#' @param map_function Mapping function: `"kosambi"` (default) or `"haldane"`.
#' @param increment Scan increment.  Either a single number giving the step
#'   count per interval (default 5), or a string like `"distance 1.0"` for
#'   a fixed cM step.
#' @param off_end Distance (in cM) to scan beyond the first and last markers
#'   (default 0).
#' @param max_bits Maximum number of inheritance-vector bits (default 16).
#' @param haplotype Logical; if `TRUE`, request haplotype reconstruction
#'   (default `FALSE`).
#' @param count_recs Logical; if `TRUE`, count observed recombinations
#'   (default `FALSE`).
#' @param heterogeneity Logical; if `TRUE`, compute HLOD under heterogeneity
#'   (default `FALSE`).
#' @param score NPL scoring function: `"all"` (default) or `"pairs"`.
#' @param discard Logical; if `TRUE`, discard uninformative unaffected
#'   individuals for speed (default `FALSE`).
#' @param gh_path Path to the GeneHunter binary (default: auto-detect).
#'
#' @return An object of class `"gh_scan"` containing:
#'   \describe{
#'     \item{total}{Data frame of combined results across all pedigrees.}
#'     \item{per_pedigree}{List of data frames, one per pedigree.}
#'     \item{recombination}{Data frame of observed recombination counts
#'       (if `count_recs = TRUE`).}
#'     \item{raw_output}{Character vector of raw GeneHunter output.}
#'     \item{analysis}{The analysis type used.}
#'     \item{map_function}{The mapping function used.}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
#' ped <- system.file("extdata", "linkped.pre", package = "rgenehunter")
#' res <- gh_scan(locus, ped)
#' plot(res)
#' }
gh_scan <- function(locus_file,
                    pedigree_file,
                    analysis = c("both", "npl", "lod"),
                    map_function = c("kosambi", "haldane"),
                    increment = 5,
                    off_end = 0,
                    max_bits = 16,
                    haplotype = FALSE,
                    count_recs = FALSE,
                    heterogeneity = FALSE,
                    score = c("all", "pairs"),
                    discard = FALSE,
                    gh_path = NULL) {

  analysis <- match.arg(analysis)
  map_function <- match.arg(map_function)
  score <- match.arg(score)

  workdir <- tempfile("gh_scan_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # Resolve locus file
  if (inherits(locus_file, "gh_map")) {
    lf <- file.path(workdir, "loci.dat")
    write_locus_file(locus_file, lf)
  } else {
    lf <- normalizePath(locus_file, mustWork = TRUE)
  }

  # Resolve pedigree file
  if (is.data.frame(pedigree_file)) {
    pf <- file.path(workdir, "ped.pre")
    write_pedigree_file(pedigree_file, pf)
  } else {
    pf <- normalizePath(pedigree_file, mustWork = TRUE)
  }

  # Build command sequence
  cmds <- character()
  cmds <- c(cmds, sprintf("load markers %s", lf))

  if (analysis != "both") {
    cmds <- c(cmds, sprintf("analysis %s", toupper(analysis)))
  }

  if (map_function == "haldane") {
    cmds <- c(cmds, "map function haldane")
  }

  if (is.numeric(increment)) {
    cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))
  } else {
    cmds <- c(cmds, sprintf("increment %s", increment))
  }

  if (off_end > 0) {
    cmds <- c(cmds, sprintf("off end %.2f", off_end))
  }

  if (max_bits != 16) {
    cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  }

  if (score == "pairs") {
    cmds <- c(cmds, "score pairs")
  }

  if (haplotype) cmds <- c(cmds, "haplotype on")
  if (count_recs) cmds <- c(cmds, "count recs on")
  if (discard) cmds <- c(cmds, "discard on")

  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))

  total_cmd <- "total stat"
  if (heterogeneity) total_cmd <- "total stat het"
  cmds <- c(cmds, total_cmd)

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  total <- parse_scan_output(out, section = "total")
  per_ped <- parse_scan_output(out, section = "pedigree")

  rec <- NULL
  if (count_recs) {
    rec <- parse_recombination_output(out)
  }

  structure(
    list(
      total = if (length(total) > 0) total[[1]] else data.frame(),
      per_pedigree = per_ped,
      recombination = rec,
      raw_output = out,
      analysis = analysis,
      map_function = map_function
    ),
    class = "gh_scan"
  )
}


#' Run a single-point linkage analysis
#'
#' Performs single-point (marker-by-marker) parametric and non-parametric
#' linkage analysis.
#'
#' @inheritParams gh_scan
#'
#' @return An object of class `"gh_scan"` (same structure as [gh_scan()]).
#'
#' @export
#' @examples
#' \dontrun{
#' locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
#' ped <- system.file("extdata", "linkped.pre", package = "rgenehunter")
#' res <- gh_single_point(locus, ped)
#' print(res$total)
#' }
gh_single_point <- function(locus_file,
                            pedigree_file,
                            analysis = c("both", "npl", "lod"),
                            max_bits = 16,
                            score = c("all", "pairs"),
                            heterogeneity = FALSE,
                            gh_path = NULL) {

  analysis <- match.arg(analysis)
  score <- match.arg(score)

  workdir <- tempfile("gh_sp_")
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
  cmds <- c(cmds, "single point on")

  if (analysis != "both") {
    cmds <- c(cmds, sprintf("analysis %s", toupper(analysis)))
  }

  if (max_bits != 16) {
    cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  }

  if (score == "pairs") cmds <- c(cmds, "score pairs")

  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))

  total_cmd <- "total stat"
  if (heterogeneity) total_cmd <- "total stat het"
  cmds <- c(cmds, total_cmd)

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  total <- parse_scan_output(out, section = "total")
  per_ped <- parse_scan_output(out, section = "pedigree")

  structure(
    list(
      total = if (length(total) > 0) total[[1]] else data.frame(),
      per_pedigree = per_ped,
      recombination = NULL,
      raw_output = out,
      analysis = analysis,
      map_function = NA_character_
    ),
    class = "gh_scan"
  )
}


#' Print method for GeneHunter scan results
#'
#' @param x A `gh_scan` object.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#' @export
print.gh_scan <- function(x, ...) {
  cat("GeneHunter linkage scan\n")
  cat(sprintf("  Analysis: %s\n", x$analysis))
  cat(sprintf("  Pedigrees: %d\n", length(x$per_pedigree)))
  if (nrow(x$total) > 0) {
    if ("marker" %in% names(x$total)) {
      cat(sprintf("  Markers: %d\n", nrow(x$total)))
    } else {
      cat(sprintf("  Positions: %d (%.1f - %.1f cM)\n",
                  nrow(x$total),
                  min(x$total$position),
                  max(x$total$position)))
    }
    cat(sprintf("  Max LOD: %.3f", max(x$total$lod_score)))
    if ("marker" %in% names(x$total)) {
      best <- which.max(x$total$lod_score)
      cat(sprintf(" at %s", x$total$marker[best]))
    } else {
      cat(sprintf(" at %.1f cM", x$total$position[which.max(x$total$lod_score)]))
    }
    cat("\n")
    cat(sprintf("  Max NPL: %.3f (p = %.4f)\n",
                max(x$total$npl_score),
                x$total$p_value[which.max(x$total$npl_score)]))
  }
  invisible(x)
}


#' Summary method for GeneHunter scan results
#'
#' @param object A `gh_scan` object.
#' @param ... Ignored.
#'
#' @return The total results data frame, invisibly.
#' @export
summary.gh_scan <- function(object, ...) {
  cat("GeneHunter Linkage Scan Summary\n")
  cat(paste(rep("=", 50), collapse = ""), "\n")

  if (nrow(object$total) == 0) {
    cat("No results available.\n")
    return(invisible(object$total))
  }

  df <- object$total
  best_lod <- which.max(df$lod_score)
  best_npl <- which.max(df$npl_score)

  cat("\nPeak LOD score:\n")
  if ("marker" %in% names(df)) {
    cat(sprintf("  LOD = %.4f at marker %s\n",
                df$lod_score[best_lod], df$marker[best_lod]))
  } else {
    cat(sprintf("  LOD = %.4f at %.2f cM\n",
                df$lod_score[best_lod], df$position[best_lod]))
  }

  cat("\nPeak NPL score:\n")
  if ("marker" %in% names(df)) {
    cat(sprintf("  NPL = %.4f (p = %.6f) at marker %s\n",
                df$npl_score[best_npl], df$p_value[best_npl],
                df$marker[best_npl]))
  } else {
    cat(sprintf("  NPL = %.4f (p = %.6f) at %.2f cM\n",
                df$npl_score[best_npl], df$p_value[best_npl],
                df$position[best_npl]))
  }

  cat(sprintf("\nInformation content range: %.2f - %.2f\n",
              min(df$information), max(df$information)))

  cat(sprintf("Number of pedigrees: %d\n", length(object$per_pedigree)))

  invisible(df)
}


#' Simulate null distribution for NPL scores
#'
#' Runs GeneHunter's simulation routine to estimate the null distribution
#' of the maximum NPL score across the genome, useful for assessing
#' genome-wide significance.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map].
#' @param pedigree_file Path to a LINKAGE-format pedigree file.
#' @param n_sims Number of simulations (default 1000).
#' @param chrom_length Chromosome length in cM (default 150).
#' @param gh_path Path to GeneHunter binary.
#'
#' @return A list with `thresholds` (named numeric vector of NPL values
#'   at various p-value thresholds) and `raw_output`.
#' @export
gh_simulate_null <- function(locus_file, pedigree_file,
                             n_sims = 1000, chrom_length = 150,
                             gh_path = NULL) {
  workdir <- tempfile("gh_sim_")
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

  cmds <- c(
    sprintf("load markers %s", lf),
    sprintf("scan pedigrees %s", pf),
    "total stat",
    sprintf("simulate %s", pf),
    as.character(n_sims),
    as.character(chrom_length)
  )

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  # Parse thresholds from output
  thresholds <- numeric()
  for (line in out) {
    m <- regmatches(line, regexec("^\\s*([.0-9]+):\\s+([0-9.eE+-]+)", line))[[1]]
    if (length(m) == 3) {
      thresholds[m[2]] <- as.numeric(m[3])
    }
    m2 <- regmatches(line, regexec("Maximum NPL seen:\\s+([0-9.eE+-]+)", line))[[1]]
    if (length(m2) == 2) {
      thresholds["max"] <- as.numeric(m2[2])
    }
  }

  list(thresholds = thresholds, raw_output = out)
}
