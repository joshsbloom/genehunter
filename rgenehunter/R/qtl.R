#' Haseman-Elston regression for QTL mapping
#'
#' Performs sib-pair regression-based linkage analysis for quantitative
#' traits using the Haseman-Elston method.  This regresses the squared
#' trait difference between sib pairs on estimated IBD sharing.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map]
#'   object.  The pedigree file must contain phenotype data.
#' @param pedigree_file Path to a LINKAGE-format pedigree file, or a data
#'   frame.  Must include quantitative trait values.
#' @param map_function Mapping function: `"kosambi"` or `"haldane"`.
#' @param increment Scan increment (steps per interval, default 5).
#' @param max_bits Maximum inheritance-vector bits (default 16).
#' @param gh_path Path to GeneHunter binary.
#'
#' @return An object of class `"gh_he"` containing:
#'   \describe{
#'     \item{results}{Data frame of Haseman-Elston results across positions.}
#'     \item{raw_output}{Raw GeneHunter output.}
#'   }
#'
#' @export
gh_haseman_elston <- function(locus_file,
                              pedigree_file,
                              map_function = c("kosambi", "haldane"),
                              increment = 5,
                              max_bits = 16,
                              gh_path = NULL) {

  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_he_")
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
  cmds <- c(cmds, sprintf("haseman elston %s", pf))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  results <- parse_he_output(out)

  structure(
    list(results = results, raw_output = out),
    class = "gh_he"
  )
}


#' Parse Haseman-Elston output
#' @param lines Output lines.
#' @return A data frame.
#' @keywords internal
parse_he_output <- function(lines) {
  header_idx <- grep("position\\s+beta\\s+LOD", lines, ignore.case = TRUE)
  if (length(header_idx) == 0) return(data.frame())

  start <- header_idx[1] + 1
  rows <- list()
  for (i in start:length(lines)) {
    line <- trimws(lines[i])
    if (nchar(line) == 0 || grepl("^(npl:|goodbye)", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 3) {
      rows[[length(rows) + 1]] <- data.frame(
        position = as.numeric(fields[1]),
        beta = as.numeric(fields[2]),
        lod = as.numeric(fields[3]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}


#' Variance-components QTL analysis
#'
#' Performs maximum-likelihood variance-components linkage analysis for
#' quantitative traits, estimating additive and (optionally) dominance
#' variance components attributable to a QTL at each map position.
#'
#' @param locus_file Path to a LINKAGE-format locus file, or a [gh_map]
#'   object.
#' @param pedigree_file Path to a LINKAGE-format pedigree file (must
#'   contain phenotype data), or a data frame.
#' @param dominance Logical; if `TRUE` (default), estimate both additive
#'   and dominance variance components.  If `FALSE`, estimate additive only.
#' @param means_by_sex Logical; if `TRUE` (default), allow sex-specific
#'   trait means.
#' @param map_function Mapping function: `"kosambi"` or `"haldane"`.
#' @param increment Scan increment (default 5).
#' @param max_bits Maximum inheritance-vector bits (default 16).
#' @param gh_path Path to GeneHunter binary.
#'
#' @return An object of class `"gh_vc"` containing:
#'   \describe{
#'     \item{results}{Data frame of variance-components results.}
#'     \item{raw_output}{Raw GeneHunter output.}
#'   }
#'
#' @export
gh_variance_components <- function(locus_file,
                                   pedigree_file,
                                   dominance = TRUE,
                                   means_by_sex = TRUE,
                                   map_function = c("kosambi", "haldane"),
                                   increment = 5,
                                   max_bits = 16,
                                   gh_path = NULL) {

  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_vc_")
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

  if (!means_by_sex) cmds <- c(cmds, "means by sex off")

  vc_cmd <- if (dominance) "variance components" else "no dom var"
  cmds <- c(cmds, sprintf("%s %s", vc_cmd, pf))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  results <- parse_vc_output(out)

  structure(
    list(results = results, raw_output = out, dominance = dominance),
    class = "gh_vc"
  )
}


#' Parse variance-components output
#' @param lines Output lines.
#' @return A data frame.
#' @keywords internal
parse_vc_output <- function(lines) {
  header_idx <- grep("position\\s+LOD", lines, ignore.case = TRUE)
  if (length(header_idx) == 0) return(data.frame())

  start <- header_idx[length(header_idx)] + 1
  rows <- list()
  for (i in start:length(lines)) {
    line <- trimws(lines[i])
    if (nchar(line) == 0 || grepl("^(npl:|goodbye)", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 2) {
      row_data <- list(
        position = as.numeric(fields[1]),
        lod = as.numeric(fields[2])
      )
      if (length(fields) >= 3) row_data$sigma2_0 <- as.numeric(fields[3])
      if (length(fields) >= 4) row_data$sigma2_1 <- as.numeric(fields[4])
      if (length(fields) >= 5) row_data$sigma2_2 <- as.numeric(fields[5])
      rows[[length(rows) + 1]] <- as.data.frame(row_data,
                                                  stringsAsFactors = FALSE)
    }
  }

  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}


#' Non-parametric QTL analysis
#'
#' Performs a non-parametric linkage analysis for quantitative traits,
#' producing Z-scores at each map position.
#'
#' @inheritParams gh_haseman_elston
#'
#' @return An object of class `"gh_npqtl"` containing:
#'   \describe{
#'     \item{raw_output}{Raw GeneHunter output.}
#'   }
#'
#' @export
gh_nonparametric_qtl <- function(locus_file,
                                 pedigree_file,
                                 map_function = c("kosambi", "haldane"),
                                 increment = 5,
                                 max_bits = 16,
                                 gh_path = NULL) {

  map_function <- match.arg(map_function)

  workdir <- tempfile("gh_npqtl_")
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
  cmds <- c(cmds, sprintf("nonparametric %s", pf))

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  structure(
    list(raw_output = out),
    class = "gh_npqtl"
  )
}


#' Maximum-likelihood variance estimation
#'
#' Estimates independent variance components for each IBD sharing
#' state (0, 1, 2 alleles shared) at each map position.
#'
#' @inheritParams gh_haseman_elston
#'
#' @return A list with `results` (data frame: position, lod, sigsq0,
#'   sigsq1, sigsq2) and `raw_output`.
#' @export
gh_ml_variance <- function(locus_file, pedigree_file,
                           map_function = c("kosambi", "haldane"),
                           increment = 5, max_bits = 16,
                           gh_path = NULL) {
  map_function <- match.arg(map_function)
  workdir <- tempfile("gh_mlv_")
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
  if (max_bits != 16) cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))
  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))
  cmds <- c(cmds, "total stat")
  cmds <- c(cmds, "ml variance")

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  results <- parse_ml_output(file.path(workdir, "ml.out"))

  structure(
    list(results = results, raw_output = out),
    class = "gh_mlv"
  )
}


#' No-dominance variance estimation
#'
#' Maximum-likelihood variance estimation under the constraint that
#' the variance is linear in IBD sharing: var(k) = a * (1 + k * z).
#'
#' @inheritParams gh_haseman_elston
#'
#' @return A list with `results` (data frame: position, lod, sigsq0,
#'   sigsq1, sigsq2) and `raw_output`.
#' @export
gh_no_dom_var <- function(locus_file, pedigree_file,
                          map_function = c("kosambi", "haldane"),
                          increment = 5, max_bits = 16,
                          gh_path = NULL) {
  map_function <- match.arg(map_function)
  workdir <- tempfile("gh_ndv_")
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
  if (max_bits != 16) cmds <- c(cmds, sprintf("max bits %d", as.integer(max_bits)))
  cmds <- c(cmds, sprintf("increment steps %d", as.integer(increment)))
  cmds <- c(cmds, sprintf("scan pedigrees %s", pf))
  cmds <- c(cmds, "total stat")
  cmds <- c(cmds, "no dom var")

  out <- gh_run(cmds, workdir = workdir, gh_path = gh_path)

  results <- parse_ml_output(file.path(workdir, "ml_ndv.out"))

  structure(
    list(results = results, raw_output = out),
    class = "gh_ndv"
  )
}


#' Parse ML variance output file (shared by ml variance and no dom var)
#' @param path Path to output file (ml.out or ml_ndv.out).
#' @return A data frame.
#' @keywords internal
parse_ml_output <- function(path) {
  if (!file.exists(path)) return(data.frame())
  raw <- readLines(path)
  if (length(raw) < 2) return(data.frame())

  rows <- list()
  for (i in 2:length(raw)) {
    line <- trimws(raw[i])
    if (nchar(line) == 0 || grepl("^\\*|^Phen|^Session", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 5) {
      rows[[length(rows) + 1]] <- data.frame(
        position = as.numeric(fields[1]),
        lod = as.numeric(fields[2]),
        sigsq0 = as.numeric(fields[3]),
        sigsq1 = as.numeric(fields[4]),
        sigsq2 = as.numeric(fields[5]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}
