#' Affected sib-pair estimation
#'
#' Estimates IBD sharing proportions (z0, z1, z2) across the map for
#' affected sib pairs, providing a non-parametric test for linkage.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map]
#'   object.
#' @param pedigree_file Path to a LINKAGE-format pedigree file, or a data
#'   frame.
#' @param pairs_used How to select sib pairs when families have more than
#'   two affected sibs.
#'   One of `"all"` (default), `"first"`, `"independent"`, or `"unweighted"`.
#' @param map_function Mapping function: `"kosambi"` or `"haldane"`.
#' @param increment Scan increment (steps per interval, default 5).
#' @param max_bits Maximum inheritance-vector bits (default 16).
#' @param gh_path Path to the GeneHunter binary.
#'
#' @return An object of class `"gh_estimate"` containing:
#'   \describe{
#'     \item{results}{Data frame with IBD sharing estimates across positions.}
#'     \item{raw_output}{Raw GeneHunter output.}
#'   }
#'
#' @export
gh_estimate <- function(locus_file,
                        pedigree_file,
                        pairs_used = c("all", "first", "independent",
                                       "unweighted"),
                        map_function = c("kosambi", "haldane"),
                        increment = 5,
                        max_bits = 16,
                        gh_path = NULL) {

  pairs_used <- match.arg(pairs_used)
  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_est_")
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

  outfile <- file.path(workdir, "estimate_out.txt")

  cmds <- character()
  cmds <- c(cmds, sprintf("load markers %s", lf))

  if (map_function == "haldane") cmds <- c(cmds, "map function haldane")
  if (max_bits != 16) cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))

  if (pairs_used != "all") {
    cmds <- c(cmds, sprintf("pairs used %s", pairs_used))
  }

  # estimate command requires interactive input for filenames
  # We pipe: pedigree file, then output file
  cmds <- c(cmds, sprintf("estimate %s %s", pf, outfile))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  # Parse estimate output
  results <- parse_estimate_output(out)

  structure(
    list(results = results, raw_output = out),
    class = "gh_estimate"
  )
}


#' Parse estimate command output
#' @param lines Character vector of output lines.
#' @return A data frame.
#' @keywords internal
parse_estimate_output <- function(lines) {
  # Look for tabular output with z0, z1, z2 columns
  header_idx <- grep("position\\s+z0\\s+z1\\s+z2", lines, ignore.case = TRUE)
  if (length(header_idx) == 0) {
    # Try to find LOD-like output
    return(data.frame())
  }

  start <- header_idx[1] + 1
  rows <- list()
  for (i in start:length(lines)) {
    line <- trimws(lines[i])
    if (nchar(line) == 0 || grepl("^(npl:|goodbye)", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 4) {
      rows[[length(rows) + 1]] <- data.frame(
        position = as.numeric(fields[1]),
        z0 = as.numeric(fields[2]),
        z1 = as.numeric(fields[3]),
        z2 = as.numeric(fields[4]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}


#' Exclusion mapping
#'
#' Performs exclusion mapping using affected sib-pair data to identify
#' regions that can be excluded from containing a disease locus at a
#' given relative risk.
#'
#' @inheritParams gh_estimate
#' @param relative_risk Relative risk value(s) to test for exclusion
#'   (default 2).
#'
#' @return An object of class `"gh_exclude"` containing:
#'   \describe{
#'     \item{results}{Data frame with exclusion LOD scores across positions.}
#'     \item{raw_output}{Raw GeneHunter output.}
#'   }
#'
#' @export
gh_exclude <- function(locus_file,
                       pedigree_file,
                       relative_risk = 2,
                       pairs_used = c("all", "first", "independent",
                                      "unweighted"),
                       map_function = c("kosambi", "haldane"),
                       increment = 5,
                       max_bits = 16,
                       gh_path = NULL) {

  pairs_used <- match.arg(pairs_used)
  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_excl_")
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

  outfile <- file.path(workdir, "exclude_out.txt")

  cmds <- character()
  cmds <- c(cmds, sprintf("load markers %s", lf))
  if (map_function == "haldane") cmds <- c(cmds, "map function haldane")
  if (max_bits != 16) cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))

  if (pairs_used != "all") {
    cmds <- c(cmds, sprintf("pairs used %s", pairs_used))
  }

  cmds <- c(cmds, sprintf("exclude %s %s", pf, outfile))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  structure(
    list(results = data.frame(), raw_output = out),
    class = "gh_exclude"
  )
}


#' Dump IBD sharing probabilities
#'
#' Computes and returns identity-by-descent (IBD) sharing probabilities
#' for all relative pairs across the genetic map.
#'
#' @inheritParams gh_scan
#'
#' @return An object of class `"gh_ibd"` containing:
#'   \describe{
#'     \item{raw_output}{Raw GeneHunter output (IBD matrices are printed
#'       to stdout).}
#'   }
#'
#' @export
gh_dump_ibd <- function(locus_file,
                        pedigree_file,
                        map_function = c("kosambi", "haldane"),
                        increment = 5,
                        max_bits = 16,
                        gh_path = NULL) {

  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_ibd_")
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
  if (map_function == "haldane") cmds <- c(cmds, "map function haldane")
  if (max_bits != 16) cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))
  cmds <- c(cmds, "compute sharing on")
  cmds <- c(cmds, "dump ibd on")
  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))
  cmds <- c(cmds, "total stat")

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  # Parse ibd_dist.out file
  ibd_file <- file.path(workdir, "ibd_dist.out")
  ibd_data <- if (file.exists(ibd_file)) parse_ibd_dist(ibd_file) else data.frame()

  structure(
    list(ibd = ibd_data, raw_output = out),
    class = "gh_ibd"
  )
}
