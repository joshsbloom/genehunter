#' Find the GeneHunter executable
#'
#' Searches for the `gh` binary in several locations: the package option
#' `rgenehunter.gh_path`, the bundled compiled copy that ships with this
#' package's source tree, and the system `PATH`.
#'
#' @return Path to the `gh` executable (character scalar).
#' @export
gh_find <- function() {
  # 1. User-configured path

  path <- getOption("rgenehunter.gh_path")
  if (!is.null(path) && nzchar(path) && file.exists(path)) {
    return(normalizePath(path))
  }

  # 2. Bundled binary next to installed package source
  pkg_dir <- system.file(package = "rgenehunter")
  bundled <- file.path(dirname(pkg_dir), "genehunter", "cgenehunter/GH-V2.1_r2", "gh")
  if (file.exists(bundled)) {
    return(normalizePath(bundled))
  }

  # 3. Adjacent to the Documents directory (common install location)
  doc_dir <- normalizePath(file.path(pkg_dir, "..", ".."), mustWork = FALSE)
  adjacent <- file.path(doc_dir, "genehunter", "cgenehunter/GH-V2.1_r2", "gh")
  if (file.exists(adjacent)) {
    return(normalizePath(adjacent))
  }

  # 4. System PATH
  sys_gh <- Sys.which("gh_genehunter")
  if (nzchar(sys_gh)) return(as.character(sys_gh))

  # 5. Common locations
  candidates <- c(
    "~/genehunter/cgenehunter/GH-V2.1_r2/gh",
    "~/Documents/genehunter/cgenehunter/GH-V2.1_r2/gh",
    "/usr/local/bin/gh_genehunter",
    "/opt/genehunter/gh"
  )
  for (cand in candidates) {
    cand <- path.expand(cand)
    if (file.exists(cand)) return(normalizePath(cand))
  }

  stop(
    "GeneHunter executable 'gh' not found. ",
    "Set options(rgenehunter.gh_path = '/path/to/gh') or ensure it is on PATH.",
    call. = FALSE
  )
}


#' Run GeneHunter commands
#'
#' Writes a sequence of GeneHunter commands to a temporary script, pipes them
#' to the `gh` binary, and returns the captured stdout as a character vector.
#'
#' @param commands Character vector of GeneHunter commands (one per element).
#' @param workdir Working directory for the GeneHunter process.  Temporary
#'   files (PostScript plots, haplotype dumps) are written here.
#' @param gh_path Path to the `gh` executable.  If `NULL`, calls [gh_find()].
#'
#' @return A character vector of stdout lines from GeneHunter.
#' @export
gh_run <- function(commands, workdir = tempdir(), gh_path = NULL) {
  if (is.null(gh_path)) gh_path <- gh_find()
  if (!file.exists(gh_path)) {
    stop("GeneHunter binary not found at: ", gh_path, call. = FALSE)
  }

  commands <- c(commands, "quit")
  script <- paste(commands, collapse = "\n")
  script_file <- tempfile("gh_script_", tmpdir = workdir, fileext = ".txt")
  writeLines(script, script_file)
  on.exit(unlink(script_file), add = TRUE)

  out <- system2(
    gh_path,
    stdin = script_file,
    stdout = TRUE,
    stderr = TRUE,
    env = character(0)
  )

  out
}


#' Parse a GeneHunter scan results table from raw output
#'
#' Extracts the columnar results produced by `scan pedigrees` or `total stat`
#' from GeneHunter's stdout.
#'
#' @param lines Character vector of GeneHunter output lines.
#' @param section One of `"pedigree"` or `"total"`.  `"pedigree"` extracts
#'   per-pedigree tables; `"total"` extracts the combined `total stat` table.
#'
#' @return A list of data frames (one per pedigree for `"pedigree"`, one
#'   element for `"total"`).  Each data frame has columns `position`,
#'   `lod_score`, `npl_score`, `p_value`, and `information`.
#' @keywords internal
parse_scan_output <- function(lines, section = "total") {
  results <- list()

  # Strip GeneHunter prompt prefixes (e.g., "npl:3> ")
  lines <- sub("^[a-z]+:\\d+>\\s*", "", lines)

  if (section == "total") {
    # Find the "Totalling pedigrees" line
    total_idx <- grep("Totalling pedigrees", lines)
    if (length(total_idx) == 0) return(list())

    # Find the header line after it
    header_idx <- grep("^position\\s+LOD", lines, ignore.case = TRUE)
    header_idx <- header_idx[header_idx > total_idx[1]]
    if (length(header_idx) == 0) return(list())

    start <- header_idx[1] + 1
    tbl <- extract_scan_table(lines, start)
    results[["total"]] <- tbl

  } else if (section == "pedigree") {
    # Find all "analyzing pedigree" lines
    ped_idx <- grep("analyzing pedigree", lines)
    for (i in seq_along(ped_idx)) {
      ped_name <- sub(".*analyzing pedigree\\s+([^.]+)\\.\\.\\.", "\\1",
                       lines[ped_idx[i]])
      # Find header after this pedigree
      header_idx <- grep("^position\\s+(LOD|lod)", lines, ignore.case = TRUE)
      header_idx <- header_idx[header_idx > ped_idx[i]]
      if (i < length(ped_idx)) {
        header_idx <- header_idx[header_idx < ped_idx[i + 1]]
      }
      if (length(header_idx) == 0) next
      start <- header_idx[1] + 1
      tbl <- extract_scan_table(lines, start)
      tbl$pedigree <- ped_name
      results[[ped_name]] <- tbl
    }
  }

  results
}


#' Extract a numeric scan table starting at a given line
#'
#' Reads consecutive lines that start with whitespace + number (or a marker
#' name for single-point mode) and parses them into a data frame.
#'
#' @param lines Character vector of output lines.
#' @param start Line index to begin reading.
#' @return A data frame with columns `position`, `lod_score`, `npl_score`,
#'   `p_value`, `information`.
#' @keywords internal
extract_scan_table <- function(lines, start) {
  positions <- character()
  lod <- numeric()
  npl <- numeric()
  pval <- numeric()
  info <- numeric()

  i <- start
  while (i <= length(lines)) {
    line <- trimws(lines[i])
    if (nchar(line) == 0 || grepl("^(analyzing|Totalling|OBSERVED|npl:|\\.\\.\\.|interval|goodbye)", line)) {
      break
    }
    # Try to parse the line
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 5) {
      positions <- c(positions, fields[1])
      lod <- c(lod, as.numeric(fields[2]))
      npl <- c(npl, as.numeric(fields[3]))
      pval <- c(pval, as.numeric(fields[4]))
      info <- c(info, as.numeric(fields[5]))
    } else {
      break
    }
    i <- i + 1
  }

  if (length(positions) == 0) {
    return(data.frame(
      position = numeric(), lod_score = numeric(), npl_score = numeric(),
      p_value = numeric(), information = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  # Determine if positions are numeric (multipoint) or marker names (single-point)
  pos_numeric <- suppressWarnings(as.numeric(positions))
  if (all(!is.na(pos_numeric))) {
    df <- data.frame(
      position = pos_numeric,
      lod_score = lod, npl_score = npl, p_value = pval, information = info,
      stringsAsFactors = FALSE
    )
  } else {
    df <- data.frame(
      marker = positions,
      position = seq_along(positions),
      lod_score = lod, npl_score = npl, p_value = pval, information = info,
      stringsAsFactors = FALSE
    )
  }

  df
}


#' Parse TDT output from GeneHunter
#'
#' @param lines Character vector of GeneHunter output lines.
#' @return A data frame with columns `marker`, `allele`, `transmitted`,
#'   `untransmitted`, `chi2`, `p_value`.
#' @keywords internal
parse_tdt_output <- function(lines) {
  # Find TDT Summary line
  tdt_start <- grep("^TDT Summary", lines)
  if (length(tdt_start) == 0) return(data.frame())

  marker_lines <- grep("^Marker\\s+", lines)
  marker_lines <- marker_lines[marker_lines >= tdt_start[1]]

  markers <- character()
  alleles <- list()

  current_marker <- NULL
  allele_rows <- list()

  for (i in seq_along(lines)) {
    if (i < tdt_start[1]) next
    line <- lines[i]

    if (grepl("^Marker\\s+", line)) {
      current_marker <- sub("^Marker\\s+(\\S+)\\s+.*", "\\1", line)
    } else if (!is.null(current_marker) && grepl("^\\s+\\d+", line)) {
      fields <- strsplit(trimws(line), "\\s+")[[1]]
      if (length(fields) >= 5) {
        allele_rows[[length(allele_rows) + 1]] <- data.frame(
          marker = current_marker,
          allele = as.integer(fields[1]),
          transmitted = as.numeric(fields[2]),
          untransmitted = as.numeric(fields[3]),
          chi2 = as.numeric(fields[4]),
          p_value = as.numeric(fields[5]),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(allele_rows) == 0) {
    return(data.frame(
      marker = character(), allele = integer(),
      transmitted = numeric(), untransmitted = numeric(),
      chi2 = numeric(), p_value = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  do.call(rbind, allele_rows)
}


#' Parse observed recombination output
#'
#' @param lines Character vector of GeneHunter output lines.
#' @return A data frame with columns `interval`, `theta`, `observed`.
#' @keywords internal
parse_recombination_output <- function(lines) {
  rec_start <- grep("^OBSERVED RECOMBINATION", lines)
  if (length(rec_start) == 0) return(data.frame())

  rows <- list()
  for (i in (rec_start[1] + 2):length(lines)) {
    line <- trimws(lines[i])
    if (nchar(line) == 0 || grepl("^(analyzing|npl:|goodbye)", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 3) {
      rows[[length(rows) + 1]] <- data.frame(
        interval = fields[1],
        theta = as.numeric(fields[2]),
        observed = as.numeric(fields[3]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0) {
    return(data.frame(
      interval = character(), theta = numeric(), observed = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  do.call(rbind, rows)
}


#' Parse IBD distribution dump file
#'
#' @param path Path to ibd_dist.out file.
#' @return A data frame with columns position, pair, prior_z0, prior_z1,
#'   prior_z2, z0, z1, z2.
#' @keywords internal
parse_ibd_dist <- function(path) {
  if (!file.exists(path)) return(data.frame())
  raw <- readLines(path)
  if (length(raw) < 2) return(data.frame())

  rows <- list()
  for (i in 2:length(raw)) {
    line <- raw[i]
    if (nchar(trimws(line)) == 0) next
    fields <- strsplit(trimws(line), "\\t+")[[1]]
    if (length(fields) >= 8) {
      rows[[length(rows) + 1]] <- data.frame(
        position = as.numeric(trimws(fields[1])),
        pair = trimws(fields[2]),
        prior_z0 = as.numeric(trimws(fields[3])),
        prior_z1 = as.numeric(trimws(fields[4])),
        prior_z2 = as.numeric(trimws(fields[5])),
        z0 = as.numeric(trimws(fields[6])),
        z1 = as.numeric(trimws(fields[7])),
        z2 = as.numeric(trimws(fields[8])),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0) return(data.frame())
  do.call(rbind, rows)
}
