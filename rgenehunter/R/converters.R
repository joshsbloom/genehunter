#' Convert common genetic data formats to LINKAGE for GeneHunter
#'
#' These converters read PLINK BED/BIM/FAM, PLINK PED/MAP, or VCF files
#' and produce LINKAGE-format locus and pedigree files that GeneHunter
#' can consume via `gh_scan()`, `gh_hmm()`, etc.
#'
#' @name converters
NULL


# ---------------- PLINK BED/BIM/FAM ----------------

.read_bim <- function(path) {
  tbl <- utils::read.table(path, header = FALSE, stringsAsFactors = FALSE)
  names(tbl) <- c("chrom", "snp_id", "cm", "bp", "a1", "a2")
  tbl
}

.read_fam <- function(path) {
  tbl <- utils::read.table(path, header = FALSE, stringsAsFactors = FALSE,
                           colClasses = "character")
  names(tbl) <- c("fid", "iid", "pid", "mid", "sex", "pheno")
  tbl$sex <- as.integer(tbl$sex)
  tbl
}

.read_bed <- function(path, n_samples, n_snps) {
  # PLINK BED format: 3 magic bytes + SNP-major packed 2-bit genotypes
  con <- file(path, "rb")
  on.exit(close(con))
  magic <- readBin(con, "raw", 3)
  if (!identical(magic, as.raw(c(0x6c, 0x1b, 0x01)))) {
    stop("Invalid PLINK BED magic bytes or file is not SNP-major")
  }
  bytes_per_snp <- (n_samples + 3L) %/% 4L
  raw_data <- readBin(con, "raw", bytes_per_snp * n_snps)
  if (length(raw_data) != bytes_per_snp * n_snps) {
    stop("BED file size mismatch")
  }

  # Decode: shape is n_snps x n_samples (row-major by SNP)
  geno <- matrix(0L, nrow = n_samples, ncol = n_snps)
  for (j in seq_len(n_snps)) {
    offset <- (j - 1L) * bytes_per_snp
    for (i in seq_len(n_samples)) {
      byte_idx <- (i - 1L) %/% 4L
      bit_idx <- ((i - 1L) %% 4L) * 2L
      b <- as.integer(raw_data[offset + byte_idx + 1L])
      geno[i, j] <- bitwAnd(bitwShiftR(b, bit_idx), 3L)
    }
  }
  geno  # codes: 0=hom A1, 1=missing, 2=het, 3=hom A2
}


#' Convert PLINK BED/BIM/FAM to LINKAGE format
#'
#' @param bed_prefix Path prefix (without extension).  Reads `.bed`, `.bim`,
#'   and `.fam`.
#' @param locus_out Output LINKAGE locus file path.
#' @param pedigree_out Output LINKAGE pedigree file path.
#' @param disease_model A [gh_disease_model] object.  Defaults to a rare
#'   dominant model.
#' @param mb_to_cm Fallback conversion rate when BIM genetic distance is 0.
#'
#' @return Named list with `locus` and `pedigree` file paths.
#' @export
plink_bed_to_linkage <- function(bed_prefix, locus_out, pedigree_out,
                                 disease_model = NULL, mb_to_cm = 1.0) {
  bim <- .read_bim(paste0(bed_prefix, ".bim"))
  fam <- .read_fam(paste0(bed_prefix, ".fam"))
  n_samples <- nrow(fam)
  n_snps <- nrow(bim)
  geno <- .read_bed(paste0(bed_prefix, ".bed"), n_samples, n_snps)

  # A1 allele count (0..2) per sample/SNP, -1 if missing
  a1_count <- matrix(-1L, n_samples, n_snps)
  a1_count[geno == 0] <- 2L
  a1_count[geno == 2] <- 1L
  a1_count[geno == 3] <- 0L

  markers <- vector("list", n_snps)
  distances <- numeric(max(n_snps - 1L, 0))
  for (j in seq_len(n_snps)) {
    valid <- a1_count[, j] >= 0
    freq_a1 <- if (sum(valid) > 0) sum(a1_count[valid, j]) / (2 * sum(valid)) else 0.5
    freq_a1 <- max(min(freq_a1, 0.999), 0.001)
    markers[[j]] <- gh_marker(bim$snp_id[j], c(freq_a1, 1 - freq_a1))
    if (j > 1L) {
      d <- bim$cm[j] - bim$cm[j - 1]
      if (d <= 0) d <- (bim$bp[j] - bim$bp[j - 1]) / 1e6 * mb_to_cm
      distances[j - 1L] <- max(d, 0.001)
    }
  }

  if (is.null(disease_model))
    disease_model <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
  gmap <- gh_map(markers, distances, disease_model)
  write_locus_file(gmap, locus_out)

  # Pedigree file
  lines <- character(n_samples)
  for (i in seq_len(n_samples)) {
    aff <- suppressWarnings(as.integer(fam$pheno[i]))
    if (is.na(aff) || !(aff %in% c(0L, 1L, 2L))) aff <- 0L
    geno_toks <- character(2 * n_snps)
    for (j in seq_len(n_snps)) {
      c <- geno[i, j]
      if (c == 0L) { geno_toks[2*(j-1)+1] <- "1"; geno_toks[2*(j-1)+2] <- "1" }
      else if (c == 2L) { geno_toks[2*(j-1)+1] <- "1"; geno_toks[2*(j-1)+2] <- "2" }
      else if (c == 3L) { geno_toks[2*(j-1)+1] <- "2"; geno_toks[2*(j-1)+2] <- "2" }
      else { geno_toks[2*(j-1)+1] <- "0"; geno_toks[2*(j-1)+2] <- "0" }
    }
    lines[i] <- paste(
      fam$fid[i], fam$iid[i], fam$pid[i], fam$mid[i],
      fam$sex[i], aff, paste(geno_toks, collapse = " "),
      sep = "\t"
    )
  }
  writeLines(lines, pedigree_out)
  list(locus = locus_out, pedigree = pedigree_out)
}


# ---------------- PLINK PED/MAP ----------------

#' Convert PLINK PED/MAP to LINKAGE format
#'
#' @param ped_path Path to PLINK PED file.
#' @param map_path Path to PLINK MAP file.
#' @param locus_out Output LINKAGE locus file path.
#' @param pedigree_out Output LINKAGE pedigree file path.
#' @param disease_model A [gh_disease_model] object.
#' @param mb_to_cm Fallback cM/Mb conversion when MAP genetic distance is 0.
#'
#' @return Named list with `locus` and `pedigree` file paths.
#' @export
plink_ped_to_linkage <- function(ped_path, map_path, locus_out, pedigree_out,
                                 disease_model = NULL, mb_to_cm = 1.0) {
  map_tbl <- utils::read.table(map_path, header = FALSE, stringsAsFactors = FALSE)
  names(map_tbl) <- c("chrom", "snp_id", "cm", "bp")
  n_snps <- nrow(map_tbl)

  raw <- readLines(ped_path)
  raw <- raw[nzchar(trimws(raw))]
  n_samples <- length(raw)

  allele_maps <- lapply(seq_len(n_snps), function(x) character())
  recoded <- matrix(0L, n_samples, 2 * n_snps)
  sample_meta <- matrix("", n_samples, 6)

  for (i in seq_along(raw)) {
    f <- strsplit(trimws(raw[i]), "\\s+")[[1]]
    sample_meta[i, ] <- f[1:6]
    geno_toks <- f[-(1:6)]
    if (length(geno_toks) != 2 * n_snps)
      stop(sprintf("PED row %d: expected %d allele tokens, got %d",
                   i, 2 * n_snps, length(geno_toks)))
    for (j in seq_len(n_snps)) {
      for (side in 0:1) {
        tok <- geno_toks[2 * (j - 1) + side + 1]
        if (tok %in% c("0", "-", "N", ".")) next
        m <- allele_maps[[j]]
        if (!(tok %in% m)) {
          if (length(m) >= 2)
            stop(sprintf("Marker %s: more than 2 alleles", map_tbl$snp_id[j]))
          m <- c(m, tok)
          allele_maps[[j]] <- m
        }
        recoded[i, 2 * (j - 1) + side + 1] <- match(tok, m)
      }
    }
  }

  markers <- vector("list", n_snps)
  distances <- numeric(max(n_snps - 1L, 0))
  for (j in seq_len(n_snps)) {
    vals <- recoded[, c(2*j-1, 2*j)]
    n1 <- sum(vals == 1L); n2 <- sum(vals == 2L)
    total <- n1 + n2
    f1 <- if (total > 0) n1 / total else 0.5
    f1 <- max(min(f1, 0.999), 0.001)
    markers[[j]] <- gh_marker(map_tbl$snp_id[j], c(f1, 1 - f1))
    if (j > 1L) {
      d <- map_tbl$cm[j] - map_tbl$cm[j - 1]
      if (d <= 0) d <- (map_tbl$bp[j] - map_tbl$bp[j - 1]) / 1e6 * mb_to_cm
      distances[j - 1L] <- max(d, 0.001)
    }
  }

  if (is.null(disease_model))
    disease_model <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
  gmap <- gh_map(markers, distances, disease_model)
  write_locus_file(gmap, locus_out)

  lines <- character(n_samples)
  for (i in seq_len(n_samples)) {
    fid <- sample_meta[i, 1]; iid <- sample_meta[i, 2]
    pid <- sample_meta[i, 3]; mid <- sample_meta[i, 4]
    sex <- sample_meta[i, 5]
    aff <- suppressWarnings(as.integer(sample_meta[i, 6]))
    if (is.na(aff) || !(aff %in% c(0L, 1L, 2L))) aff <- 0L
    geno_str <- paste(recoded[i, ], collapse = " ")
    lines[i] <- paste(fid, iid, pid, mid, sex, aff, geno_str, sep = "\t")
  }
  writeLines(lines, pedigree_out)
  list(locus = locus_out, pedigree = pedigree_out)
}


# ---------------- VCF ----------------

#' Convert VCF to LINKAGE format
#'
#' VCF files lack pedigree information, so you must supply it separately.
#'
#' @param vcf_path Path to a `.vcf` or `.vcf.gz` file.
#' @param pedigree Path to a PLINK FAM file, or a data frame with columns
#'   `fid`, `iid`, `pid`, `mid`, `sex` (and optionally `pheno`).
#' @param locus_out Output LINKAGE locus file path.
#' @param pedigree_out Output LINKAGE pedigree file path.
#' @param region Optional `c(chrom, start_bp, end_bp)` to restrict parsing.
#' @param disease_model A [gh_disease_model] object.
#' @param sample_phenotypes Optional named integer vector of 0/1/2 values
#'   keyed by sample ID (overrides the FAM phenotype column).
#' @param mb_to_cm cM-per-Mb approximation for inter-marker distances.
#'
#' @return Named list with `locus` and `pedigree` file paths.
#' @export
vcf_to_linkage <- function(vcf_path, pedigree, locus_out, pedigree_out,
                           region = NULL, disease_model = NULL,
                           sample_phenotypes = NULL, mb_to_cm = 1.0) {

  # Build pedigree lookup
  if (is.character(pedigree) && length(pedigree) == 1L) {
    ped_tbl <- .read_fam(pedigree)
  } else if (is.data.frame(pedigree)) {
    ped_tbl <- pedigree
    if (!all(c("fid", "iid", "pid", "mid", "sex") %in% names(ped_tbl)))
      stop("pedigree data frame must have columns fid, iid, pid, mid, sex")
    if (!"pheno" %in% names(ped_tbl)) ped_tbl$pheno <- "0"
  } else {
    stop("pedigree must be a FAM file path or data frame")
  }
  ped_lookup <- split(ped_tbl, ped_tbl$iid)

  # Open VCF (handle .gz)
  con <- if (grepl("\\.gz$", vcf_path)) gzfile(vcf_path, "r") else file(vcf_path, "r")
  on.exit(close(con))

  vcf_samples <- character()
  snp_ids <- character()
  bps <- integer()
  chroms <- character()
  freq_alts <- numeric()
  genos <- list()

  repeat {
    line <- readLines(con, n = 1L)
    if (length(line) == 0L) break
    if (startsWith(line, "##")) next
    if (startsWith(line, "#CHROM")) {
      vcf_samples <- strsplit(line, "\t")[[1]][-(1:9)]
      next
    }
    if (!nzchar(line)) next
    f <- strsplit(line, "\t")[[1]]
    chrom <- f[1]; pos <- as.integer(f[2]); vid <- f[3]
    alt <- f[5]
    if (!is.null(region)) {
      if (chrom != region[1] || pos < as.integer(region[2]) ||
          pos > as.integer(region[3])) next
    }
    if (grepl(",", alt)) next  # skip multi-allelic
    fmt <- strsplit(f[9], ":")[[1]]
    if (!("GT" %in% fmt)) next
    gt_idx <- match("GT", fmt)

    a1_count <- 0L; n_called <- 0L
    row_genos <- character(2 * length(vcf_samples))
    for (k in seq_along(vcf_samples)) {
      sub <- strsplit(f[9 + k], ":")[[1]]
      gt <- if (gt_idx <= length(sub)) sub[gt_idx] else "./."
      sep <- if (grepl("/", gt)) "/" else "|"
      if (!grepl(sep, gt, fixed = TRUE)) {
        row_genos[2*k-1] <- "0"; row_genos[2*k] <- "0"; next
      }
      parts <- strsplit(gt, sep, fixed = TRUE)[[1]]
      if (any(parts %in% c(".", ""))) {
        row_genos[2*k-1] <- "0"; row_genos[2*k] <- "0"; next
      }
      ai <- suppressWarnings(as.integer(parts[1]))
      bi <- suppressWarnings(as.integer(parts[2]))
      if (is.na(ai) || is.na(bi)) {
        row_genos[2*k-1] <- "0"; row_genos[2*k] <- "0"; next
      }
      row_genos[2*k-1] <- as.character(ai + 1L)
      row_genos[2*k]   <- as.character(bi + 1L)
      a1_count <- a1_count + ai + bi
      n_called <- n_called + 2L
    }
    name <- if (vid != ".") vid else sprintf("%s:%d", chrom, pos)
    snp_ids <- c(snp_ids, name)
    chroms <- c(chroms, chrom)
    bps <- c(bps, pos)
    f_alt <- if (n_called > 0) a1_count / n_called else 0.5
    freq_alts <- c(freq_alts, max(min(f_alt, 0.999), 0.001))
    genos[[length(genos) + 1L]] <- row_genos
  }

  n_snps <- length(snp_ids)
  if (n_snps == 0L) stop("No variants found in VCF (after filtering)")

  markers <- vector("list", n_snps)
  distances <- numeric(max(n_snps - 1L, 0L))
  for (j in seq_len(n_snps)) {
    markers[[j]] <- gh_marker(snp_ids[j], c(1 - freq_alts[j], freq_alts[j]))
    if (j > 1L) {
      d <- (bps[j] - bps[j - 1L]) / 1e6 * mb_to_cm
      distances[j - 1L] <- max(d, 0.001)
    }
  }
  if (is.null(disease_model))
    disease_model <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
  gmap <- gh_map(markers, distances, disease_model)
  write_locus_file(gmap, locus_out)

  # Pedigree file: one row per VCF sample
  lines <- character(length(vcf_samples))
  for (k in seq_along(vcf_samples)) {
    sample <- vcf_samples[k]
    info <- ped_lookup[[sample]]
    if (is.null(info) || nrow(info) == 0L) {
      fid <- sample; iid <- sample; pid <- "0"; mid <- "0"; sex <- 0L; pheno <- "0"
    } else {
      fid <- info$fid[1]; iid <- info$iid[1]; pid <- info$pid[1]
      mid <- info$mid[1]; sex <- info$sex[1]; pheno <- info$pheno[1]
    }
    aff <- suppressWarnings(as.integer(pheno))
    if (is.na(aff) || !(aff %in% c(0L, 1L, 2L))) aff <- 0L
    if (!is.null(sample_phenotypes) && sample %in% names(sample_phenotypes))
      aff <- as.integer(sample_phenotypes[sample])

    geno_toks <- character(2 * n_snps)
    for (j in seq_len(n_snps)) {
      geno_toks[2*(j-1)+1] <- genos[[j]][2*k-1]
      geno_toks[2*(j-1)+2] <- genos[[j]][2*k]
    }
    lines[k] <- paste(fid, iid, pid, mid, sex, aff,
                      paste(geno_toks, collapse = " "), sep = "\t")
  }
  writeLines(lines, pedigree_out)
  list(locus = locus_out, pedigree = pedigree_out)
}
