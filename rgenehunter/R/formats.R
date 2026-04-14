#' Create a marker definition
#'
#' Constructs a list describing a single genetic marker for use in a
#' GeneHunter locus file.
#'
#' @param name Character name of the marker (e.g., `"D25S999"`).
#' @param allele_freqs Numeric vector of allele frequencies (must sum to 1).
#'
#' @return A list with class `"gh_marker"` containing `name` and
#'   `allele_freqs`.
#' @export
#' @examples
#' m <- gh_marker("D25S999", c(0.2, 0.2, 0.2, 0.2, 0.2))
gh_marker <- function(name, allele_freqs) {
  if (abs(sum(allele_freqs) - 1.0) > 1e-6) {
    stop("Allele frequencies must sum to 1.0", call. = FALSE)
  }
  structure(
    list(name = name, allele_freqs = allele_freqs),
    class = "gh_marker"
  )
}


#' Create a disease model
#'
#' Defines the disease locus parameters for parametric linkage analysis.
#'
#' @param disease_allele_freq Frequency of the disease allele (scalar between
#'   0 and 1).
#' @param penetrances Numeric vector of length 3 giving penetrance for
#'   homozygous-normal, heterozygous, and homozygous-affected genotypes.
#'   For a fully penetrant dominant model, use `c(0, 1, 1)`.
#'
#' @return A list with class `"gh_disease_model"`.
#' @export
#' @examples
#' # Dominant model with 99.9% penetrance
#' dm <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
gh_disease_model <- function(disease_allele_freq, penetrances) {
  if (length(penetrances) != 3) {
    stop("penetrances must have exactly 3 values (hom-normal, het, hom-affected)",
         call. = FALSE)
  }
  structure(
    list(
      disease_allele_freq = disease_allele_freq,
      penetrances = penetrances
    ),
    class = "gh_disease_model"
  )
}


#' Create a genetic map
#'
#' Defines the marker order and inter-marker distances for a GeneHunter
#' analysis.
#'
#' @param markers A list of [gh_marker] objects.
#' @param distances Numeric vector of inter-marker distances in centiMorgans
#'   (length = `length(markers) - 1`).
#' @param disease_model A [gh_disease_model] object.
#'
#' @return A list with class `"gh_map"`.
#' @export
gh_map <- function(markers, distances, disease_model) {
  if (length(distances) != length(markers) - 1) {
    stop("distances must have length(markers) - 1 elements", call. = FALSE)
  }
  structure(
    list(
      markers = markers,
      distances = distances,
      disease_model = disease_model
    ),
    class = "gh_map"
  )
}


#' Write a LINKAGE-format locus file
#'
#' Converts a [gh_map] object into a LINKAGE parameter file that GeneHunter
#' can read with `load markers`.
#'
#' @param map A [gh_map] object.
#' @param file Path to the output file.
#'
#' @return The file path (invisibly).
#' @export
write_locus_file <- function(map, file) {
  n_loci <- length(map$markers) + 1  # disease + markers
  dm <- map$disease_model
  markers <- map$markers

  lines <- character()

  # Line 1: num_loci risk_locus sexlinked program
  lines <- c(lines, sprintf("%d 0 0 5", n_loci))

  # Line 2: mutation info
  lines <- c(lines, "0 0.0 0.0 0")

  # Line 3: map order (1-indexed)
  lines <- c(lines, paste(seq_len(n_loci), collapse = " "))

  # Disease locus
  lines <- c(lines, sprintf("1 2"))
  lines <- c(lines, sprintf("%.6f %.6f",
                              1 - dm$disease_allele_freq,
                              dm$disease_allele_freq))
  lines <- c(lines, "1")  # 1 liability class
  lines <- c(lines, sprintf("%.6f %.6f %.6f",
                              dm$penetrances[1], dm$penetrances[2],
                              dm$penetrances[3]))

  # Marker loci
  for (m in markers) {
    lines <- c(lines, sprintf("3 %d # %s", length(m$allele_freqs), m$name))
    lines <- c(lines, paste(sprintf("%.4f", m$allele_freqs), collapse = " "))
  }

  # Recombination info
  lines <- c(lines, "0 0")  # sex difference, interference

  # Convert cM distances to recombination fractions (Kosambi)
  thetas <- cm_to_theta(map$distances, map_function = "kosambi")
  # Need n_loci - 1 values: first is disease-to-marker1 (0.5 = unlinked),

  # then marker-to-marker distances
  all_thetas <- c(0.5, thetas)
  lines <- c(lines, paste(sprintf("%.6f", all_thetas), collapse = " "))

  # Vary line
  lines <- c(lines, "1 0.1 0.45")


  writeLines(lines, file)
  invisible(file)
}


#' Read a LINKAGE-format locus file
#'
#' Parses a GeneHunter / LINKAGE parameter file and returns a [gh_map]
#' object.
#'
#' @param file Path to the locus file.
#'
#' @return A [gh_map] object.
#' @export
read_locus_file <- function(file) {
  raw <- readLines(file)

  # Strip inline comments (everything after "<<")
  raw <- sub("<<.*$", "", raw)
  # Remove blank lines
  raw <- raw[nzchar(trimws(raw))]

  # Line 1: num_loci ...
  fields1 <- strsplit(trimws(raw[1]), "\\s+")[[1]]
  n_loci <- as.integer(fields1[1])

  # Line 2: mutation (skip)
  # Line 3: map order (skip - we infer from marker order)
  pos <- 4

  # Disease locus: "1 2" (type, num_alleles)
  pos <- pos + 1  # skip disease header, go to frequencies
  dis_freq_fields <- as.numeric(strsplit(trimws(raw[pos]), "\\s+")[[1]])
  dis_freq_fields <- dis_freq_fields[!is.na(dis_freq_fields)]
  pos <- pos + 1
  n_liab <- as.integer(strsplit(trimws(raw[pos]), "\\s+")[[1]][1])
  pos <- pos + 1
  pen_fields <- as.numeric(strsplit(trimws(raw[pos]), "\\s+")[[1]])
  pen_fields <- pen_fields[!is.na(pen_fields)]
  pos <- pos + 1

  disease_model <- gh_disease_model(dis_freq_fields[2], pen_fields[1:3])

  # Marker loci
  n_markers <- n_loci - 1
  markers <- list()
  for (i in seq_len(n_markers)) {
    marker_line <- trimws(raw[pos])
    # Parse marker name from "3 N # name" pattern
    name_match <- regmatches(marker_line,
                              regexpr("#\\s*[^<]+", marker_line))
    if (length(name_match) > 0 && nzchar(name_match)) {
      mname <- trimws(sub("^#\\s*", "", name_match))
    } else {
      mname <- paste0("marker", i)
    }
    parts <- strsplit(marker_line, "\\s+")[[1]]
    n_alleles <- as.integer(parts[2])
    pos <- pos + 1
    freq_fields <- as.numeric(strsplit(trimws(raw[pos]), "\\s+")[[1]])
    freq_fields <- freq_fields[!is.na(freq_fields)]
    pos <- pos + 1
    markers[[i]] <- gh_marker(mname, freq_fields[seq_len(n_alleles)])
  }

  # Recombination section
  # "0 0" sex difference line
  pos <- pos + 1  # skip sex_diff line, now at recombination values
  theta_line <- trimws(raw[pos])
  thetas <- as.numeric(strsplit(theta_line, "\\s+")[[1]])
  thetas <- thetas[!is.na(thetas)]
  # First theta is disease-to-marker1 (usually unlinked), rest are inter-marker
  inter_thetas <- thetas[-1]

  distances <- theta_to_cm(inter_thetas, map_function = "kosambi")

  gh_map(markers, distances, disease_model)
}


#' Write a LINKAGE-format pedigree file
#'
#' Converts a data frame of pedigree data into the raw LINKAGE pre-MAKEPED
#' format that GeneHunter expects.
#'
#' @param ped A data frame with columns:
#'   \describe{
#'     \item{ped_id}{Pedigree identifier (character or integer).}
#'     \item{ind_id}{Individual identifier.}
#'     \item{father_id}{Father's ID (0 for founders).}
#'     \item{mother_id}{Mother's ID (0 for founders).}
#'     \item{sex}{1 = male, 2 = female.}
#'     \item{affected}{0 = unknown, 1 = unaffected, 2 = affected.}
#'   }
#'   Additional columns named `marker1_1`, `marker1_2`, `marker2_1`,
#'   `marker2_2`, etc. hold genotype data (allele pairs per marker, 0 =
#'   missing).  Alternatively, a list-column `genotypes` where each element
#'   is an integer vector of allele pairs.
#' @param file Path to the output file.
#' @param phenotypes Optional character vector naming columns that contain
#'   quantitative trait values (appended after genotypes).
#'
#' @return The file path (invisibly).
#' @export
write_pedigree_file <- function(ped, file, phenotypes = NULL) {
  required <- c("ped_id", "ind_id", "father_id", "mother_id", "sex",
                 "affected")
  missing <- setdiff(required, names(ped))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }

  lines <- character(nrow(ped))

  # Identify genotype columns
  geno_cols <- grep("^marker\\d+_[12]$", names(ped), value = TRUE)
  has_list_geno <- "genotypes" %in% names(ped)

  for (i in seq_len(nrow(ped))) {
    row <- ped[i, ]
    base <- sprintf("%s\t%s\t%s\t%s\t%d\t%d",
                     as.character(row$ped_id),
                     as.character(row$ind_id),
                     as.character(row$father_id),
                     as.character(row$mother_id),
                     as.integer(row$sex),
                     as.integer(row$affected))

    if (has_list_geno) {
      geno_str <- paste(row$genotypes[[1]], collapse = " ")
    } else if (length(geno_cols) > 0) {
      geno_str <- paste(as.integer(unlist(row[geno_cols])), collapse = " ")
    } else {
      geno_str <- ""
    }

    parts <- base
    if (nzchar(geno_str)) parts <- paste(parts, geno_str, sep = "\t")

    if (!is.null(phenotypes)) {
      pheno_vals <- unlist(row[phenotypes])
      pheno_str <- paste(ifelse(is.na(pheno_vals), "-",
                                 as.character(pheno_vals)),
                          collapse = " ")
      parts <- paste(parts, pheno_str, sep = "\t")
    }

    lines[i] <- parts
  }

  writeLines(lines, file)
  invisible(file)
}


#' Read a LINKAGE-format pedigree file
#'
#' Parses a GeneHunter pedigree file into a data frame.
#'
#' @param file Path to the pedigree file.
#' @param n_markers Number of markers (needed to determine column boundaries).
#'
#' @return A data frame with columns `ped_id`, `ind_id`, `father_id`,
#'   `mother_id`, `sex`, `affected`, and paired allele columns
#'   `marker1_1`, `marker1_2`, ..., `markerN_1`, `markerN_2`.
#' @export
read_pedigree_file <- function(file, n_markers) {
  raw <- readLines(file)
  raw <- raw[nzchar(trimws(raw))]

  rows <- lapply(raw, function(line) {
    fields <- strsplit(trimws(line), "\\s+")[[1]]
    base <- data.frame(
      ped_id = fields[1],
      ind_id = fields[2],
      father_id = fields[3],
      mother_id = fields[4],
      sex = as.integer(fields[5]),
      affected = as.integer(fields[6]),
      stringsAsFactors = FALSE
    )

    # Genotype columns start at field 7
    geno_start <- 7
    for (m in seq_len(n_markers)) {
      idx1 <- geno_start + (m - 1) * 2
      idx2 <- idx1 + 1
      a1 <- if (idx1 <= length(fields)) as.integer(fields[idx1]) else 0L
      a2 <- if (idx2 <= length(fields)) as.integer(fields[idx2]) else 0L
      base[[paste0("marker", m, "_1")]] <- a1
      base[[paste0("marker", m, "_2")]] <- a2
    }

    base
  })

  do.call(rbind, rows)
}


#' Convert centiMorgans to recombination fractions
#'
#' @param cm Numeric vector of distances in centiMorgans.
#' @param map_function Either `"kosambi"` or `"haldane"`.
#'
#' @return Numeric vector of recombination fractions.
#' @export
cm_to_theta <- function(cm, map_function = c("kosambi", "haldane")) {
  map_function <- match.arg(map_function)
  m <- cm / 100  # convert cM to Morgans
  if (map_function == "haldane") {
    0.5 * (1 - exp(-2 * m))
  } else {
    0.5 * tanh(2 * m)
  }
}


#' Convert recombination fractions to centiMorgans
#'
#' @param theta Numeric vector of recombination fractions.
#' @param map_function Either `"kosambi"` or `"haldane"`.
#'
#' @return Numeric vector of distances in centiMorgans.
#' @export
theta_to_cm <- function(theta, map_function = c("kosambi", "haldane")) {
  map_function <- match.arg(map_function)
  if (map_function == "haldane") {
    -50 * log(1 - 2 * theta)
  } else {
    25 * log((1 + 2 * theta) / (1 - 2 * theta))
  }
}
