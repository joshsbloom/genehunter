#!/usr/bin/env Rscript
# Test QTL scans using GeneHunter via rgenehunter
#
# Simulates sib-pair families with a quantitative trait linked to a
# QTL between markers 5 and 6 on a 10-marker map.  Runs:
#   1. Multipoint linkage scan (LOD + NPL)
#   2. Single-point analysis
#   3. Haseman-Elston regression
#   4. Variance components
# Plots all results to a single multi-panel PDF.

library(rgenehunter)

set.seed(12345)

# ----- Parameters -----
n_fam       <- 30        # number of families
n_sibs      <- 4         # siblings per family
n_markers   <- 10        # biallelic markers
theta_map   <- rep(0.10, n_markers - 1)  # ~10 cM apart
qtl_pos     <- 5         # QTL between markers 5 and 6
qtl_effect  <- 3.0       # additive QTL effect
noise_sd    <- 2.0       # residual trait SD

# ----- Simulate families -----
# For each family: 2 founders (parents), n_sibs children
# Parents are heterozygous at all markers (alleles 1/2)
# Children inherit with recombination

simulate_offspring_haplotype <- function(parent_hap1, parent_hap2, theta) {
  M <- length(parent_hap1)
  # Start on a random parental haplotype
  state <- sample(1:2, 1)
  out <- integer(M)
  out[1] <- if (state == 1) parent_hap1[1] else parent_hap2[1]
  for (m in 2:M) {
    if (runif(1) < theta[m - 1]) state <- 3L - state
    out[m] <- if (state == 1) parent_hap1[m] else parent_hap2[m]
  }
  out
}

# Build pedigree data
ped_id    <- character()
ind_id    <- character()
father_id <- character()
mother_id <- character()
sex_col   <- integer()
aff_col   <- integer()
geno_mat  <- NULL     # n_ind x 2*n_markers
trait_val <- numeric()

for (fam in seq_len(n_fam)) {
  fam_name <- sprintf("fam%d", fam)

  # Father: two haplotypes — random biallelic
  father_h1 <- sample(1:2, n_markers, replace = TRUE)
  father_h2 <- sample(1:2, n_markers, replace = TRUE)

  # Mother: two haplotypes
  mother_h1 <- sample(1:2, n_markers, replace = TRUE)
  mother_h2 <- sample(1:2, n_markers, replace = TRUE)

  # Count parental QTL alleles (allele 2 is "high" allele)
  # QTL is between markers 5 and 6; use marker 5 haplotype as proxy
  father_qtl_h1 <- father_h1[qtl_pos]
  father_qtl_h2 <- father_h2[qtl_pos]
  mother_qtl_h1 <- mother_h1[qtl_pos]
  mother_qtl_h2 <- mother_h2[qtl_pos]

  # Parents: ungenotyped founders (0 0 at all markers)
  ped_id    <- c(ped_id, fam_name, fam_name)
  ind_id    <- c(ind_id, "1", "2")
  father_id <- c(father_id, "0", "0")
  mother_id <- c(mother_id, "0", "0")
  sex_col   <- c(sex_col, 1L, 2L)
  aff_col   <- c(aff_col, 0L, 0L)
  trait_val <- c(trait_val, NA, NA)

  parent_geno <- rep(0L, 2 * n_markers)
  geno_mat <- rbind(geno_mat, parent_geno, parent_geno)

  # Children
  for (sib in seq_len(n_sibs)) {
    child_name <- as.character(10 + sib)
    # Inherit from father
    child_pat <- simulate_offspring_haplotype(father_h1, father_h2, theta_map)
    # Inherit from mother
    child_mat <- simulate_offspring_haplotype(mother_h1, mother_h2, theta_map)

    # Genotype: interleave alleles
    child_geno <- integer(2 * n_markers)
    for (m in seq_len(n_markers)) {
      child_geno[2 * (m - 1) + 1] <- child_pat[m]
      child_geno[2 * (m - 1) + 2] <- child_mat[m]
    }

    # Quantitative trait: based on QTL alleles
    qtl_dose <- (child_pat[qtl_pos] == 2) + (child_mat[qtl_pos] == 2)
    phenotype <- qtl_dose * qtl_effect + rnorm(1, sd = noise_sd)

    # Affected if above-median QTL dose (dose >= 1)
    affected <- if (qtl_dose >= 1) 2L else 1L

    ped_id    <- c(ped_id, fam_name)
    ind_id    <- c(ind_id, child_name)
    father_id <- c(father_id, "1")
    mother_id <- c(mother_id, "2")
    sex_col   <- c(sex_col, sample(1:2, 1))
    aff_col   <- c(aff_col, affected)
    trait_val <- c(trait_val, phenotype)
    geno_mat  <- rbind(geno_mat, child_geno)
  }
}

# ----- Write LINKAGE files -----
workdir <- tempfile("qtl_test_")
dir.create(workdir, recursive = TRUE)

# Locus file: disease + markers + phenotype
locus_file <- file.path(workdir, "loci.dat")
n_loci <- 1 + n_markers + 1  # disease + markers + 1 phenotype

locus_lines <- character()
locus_lines <- c(locus_lines, sprintf("%d 0 0 5", n_loci))
locus_lines <- c(locus_lines, "0 0.0 0.0 0")
locus_lines <- c(locus_lines, paste(seq_len(n_loci), collapse = " "))

# Disease locus (type 1)
locus_lines <- c(locus_lines, "1 2")
locus_lines <- c(locus_lines, "0.99 0.01")
locus_lines <- c(locus_lines, "1")
locus_lines <- c(locus_lines, "0.001 0.999 0.999")

# Marker loci (type 3)
for (m in seq_len(n_markers)) {
  locus_lines <- c(locus_lines, sprintf("3 2 # m%d", m))
  locus_lines <- c(locus_lines, "0.5000 0.5000")
}

# Phenotype locus (type 0)
locus_lines <- c(locus_lines, "0 2 # qtl_trait")
locus_lines <- c(locus_lines, "0 0")         # skip line 1
locus_lines <- c(locus_lines, "0")           # skip line 2
locus_lines <- c(locus_lines, "0 0 0")       # skip line 3
locus_lines <- c(locus_lines, "0")           # skip line 4
locus_lines <- c(locus_lines, "0")           # skip line 5

# Recombination section
locus_lines <- c(locus_lines, "0 0")
thetas <- cm_to_theta(rep(10, n_markers - 1))
all_thetas <- c(0.5, thetas, 0.5)  # disease-m1, inter-marker, last-phenotype
locus_lines <- c(locus_lines, paste(sprintf("%.6f", all_thetas), collapse = " "))
locus_lines <- c(locus_lines, "1 0.1 0.45")

writeLines(locus_lines, locus_file)

# Pedigree file: ped ind father mother sex affected genotypes phenotype
ped_file <- file.path(workdir, "ped.pre")
ped_lines <- character()
for (i in seq_along(ped_id)) {
  geno_str <- paste(geno_mat[i, ], collapse = " ")
  pheno_str <- if (is.na(trait_val[i])) "-" else sprintf("%.2f", trait_val[i])
  ped_lines <- c(ped_lines, paste(
    ped_id[i], ind_id[i], father_id[i], mother_id[i],
    sex_col[i], aff_col[i], geno_str, pheno_str,
    sep = "\t"
  ))
}
writeLines(ped_lines, ped_file)

cat(sprintf("Data: %d families, %d individuals, %d markers\n",
            n_fam, length(ped_id), n_markers))
cat(sprintf("Files: %s\n        %s\n", locus_file, ped_file))

# ----- Find gh binary -----
gh_path <- tryCatch(gh_find(), error = function(e) NULL)
if (is.null(gh_path)) {
  # Try the local build
  gh_path <- file.path(dirname(getwd()), "cgenehunter/GH-V2.1_r2", "gh")
  if (!file.exists(gh_path)) {
    gh_path <- normalizePath("../cgenehunter/GH-V2.1_r2/gh", mustWork = FALSE)
  }
}
options(rgenehunter.gh_path = gh_path)
cat(sprintf("Using gh: %s\n", gh_path))

# ----- 1. Multipoint linkage scan -----
cat("\n=== Multipoint Linkage Scan ===\n")
scan_cmds <- c(
  sprintf("load markers %s", locus_file),
  "increment steps 5",
  sprintf("scan pedigrees %s", ped_file),
  "total stat"
)
scan_out <- gh_run(scan_cmds, workdir = workdir)
scan_total <- rgenehunter:::parse_scan_output(scan_out, section = "total")
if (length(scan_total) > 0) {
  scan_df <- scan_total[[1]]
  # GH reports positions in Morgans; convert to cM
  scan_df$position <- scan_df$position * 100
  cat(sprintf("  Positions: %d\n", nrow(scan_df)))
  cat(sprintf("  Max LOD: %.3f at %.1f cM\n",
              max(scan_df$lod_score),
              scan_df$position[which.max(scan_df$lod_score)]))
  cat(sprintf("  Max NPL: %.3f (p=%.4f)\n",
              max(scan_df$npl_score),
              scan_df$p_value[which.max(scan_df$npl_score)]))
} else {
  scan_df <- NULL
  cat("  No scan results parsed.\n")
}

# ----- 2. Single-point analysis -----
cat("\n=== Single-Point Analysis ===\n")
sp_cmds <- c(
  sprintf("load markers %s", locus_file),
  "single point on",
  sprintf("scan pedigrees %s", ped_file),
  "total stat"
)
sp_out <- gh_run(sp_cmds, workdir = workdir)
sp_total <- rgenehunter:::parse_scan_output(sp_out, section = "total")
if (length(sp_total) > 0) {
  sp_df <- sp_total[[1]]
  cat(sprintf("  Markers: %d\n", nrow(sp_df)))
  best_sp <- which.max(sp_df$lod_score)
  cat(sprintf("  Max LOD: %.3f at %s\n",
              sp_df$lod_score[best_sp],
              if ("marker" %in% names(sp_df)) sp_df$marker[best_sp] else sp_df$position[best_sp]))
} else {
  sp_df <- NULL
  cat("  No single-point results parsed.\n")
}

# ----- 3. Haseman-Elston -----
cat("\n=== Haseman-Elston QTL ===\n")
he_trad_file <- file.path(workdir, "he_trad.out")
he_em_file   <- file.path(workdir, "he_em.out")
he_cmds <- c(
  sprintf("load markers %s", locus_file),
  "increment steps 5",
  sprintf("scan pedigrees %s", ped_file),
  "total stat",
  "haseman elston",
  he_trad_file,
  he_em_file
)
he_out <- gh_run(he_cmds, workdir = workdir)

# Parse H-E output: look for the traditional regression table
he_header <- grep("position\\s+beta\\s+(lod|LOD)", he_out, ignore.case = TRUE)
he_df <- NULL
if (length(he_header) > 0) {
  start <- he_header[length(he_header)] + 1
  pos_he <- numeric()
  beta_he <- numeric()
  lod_he <- numeric()
  for (i in start:length(he_out)) {
    line <- trimws(he_out[i])
    if (nchar(line) == 0 || grepl("^(npl:|goodbye|file|\\*)", line)) break
    fields <- strsplit(line, "\\s+")[[1]]
    if (length(fields) >= 3) {
      pos_he <- c(pos_he, as.numeric(fields[1]))
      beta_he <- c(beta_he, as.numeric(fields[2]))
      lod_he <- c(lod_he, as.numeric(fields[3]))
    }
  }
  if (length(pos_he) > 0) {
    he_df <- data.frame(position = pos_he, beta = beta_he, lod = lod_he)
    cat(sprintf("  Positions: %d\n", nrow(he_df)))
    cat(sprintf("  Max LOD: %.3f at %.1f cM\n",
                max(he_df$lod), he_df$position[which.max(he_df$lod)]))
  }
}
if (is.null(he_df)) {
  # H-E can crash on some datasets due to GeneHunter memory issues
  cat("  H-E not available (GeneHunter internal error with this dataset).\n")
}

# ----- 4. Variance Components -----
cat("\n=== Variance Components QTL ===\n")
vc_out_file  <- file.path(workdir, "vc.out")
vc_corr_file <- file.path(workdir, "corr.out")
vc_cmds <- c(
  sprintf("load markers %s", locus_file),
  "increment steps 5",
  sprintf("scan pedigrees %s", ped_file),
  "total stat",
  "variance components",
  "y",            # include polygenic dominance
  "y",            # include QTL dominance
  vc_out_file,    # file to store variance components
  vc_corr_file,   # file to store parameter correlations
  "n"             # manually enter starting values? no
)
vc_out <- gh_run(vc_cmds, workdir = workdir)

# Parse VC output from file (GH writes results to vc_out_file)
vc_df <- NULL
if (file.exists(vc_out_file)) {
  vc_raw <- readLines(vc_out_file)
  # Header: pos LOD Mean(M) Mean(F) ... ; data starts at line 2
  if (length(vc_raw) > 1) {
    pos_vc <- numeric()
    lod_vc <- numeric()
    for (i in 2:length(vc_raw)) {
      fields <- strsplit(trimws(vc_raw[i]), "\\s+")[[1]]
      if (length(fields) >= 2 && grepl("^[0-9.-]", fields[1])) {
        pos_vc <- c(pos_vc, as.numeric(fields[1]))
        lod_vc <- c(lod_vc, as.numeric(fields[2]))
      }
    }
    if (length(pos_vc) > 0) {
      # Convert from Morgans to cM for consistent units
      vc_df <- data.frame(position = pos_vc * 100, lod = lod_vc)
    }
  }
}
if (!is.null(vc_df)) {
  cat(sprintf("  Positions: %d\n", nrow(vc_df)))
  cat(sprintf("  Max LOD: %.3f at %.1f cM\n",
              max(vc_df$lod), vc_df$position[which.max(vc_df$lod)]))
} else {
  cat("  No VC results parsed.\n")
  errs <- grep("error|ERROR", vc_out, value = TRUE)
  if (length(errs) > 0) cat("  Errors: ", paste(errs[1:min(3, length(errs))], collapse = "\n  "), "\n")
}

# ----- Plot -----
out_pdf <- "test_qtl_scan.pdf"
pdf(out_pdf, width = 10, height = 10)
par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))

# True QTL position (between markers 5 and 6)
qtl_cm <- (qtl_pos - 1) * 10  # marker 5 is at 40 cM (0-indexed: 0,10,20,30,40)

# Panel 1: Multipoint LOD
if (!is.null(scan_df)) {
  plot(scan_df$position, scan_df$lod_score, type = "l", lwd = 2,
       col = "steelblue",
       xlab = "Position (cM)", ylab = "LOD Score",
       main = "Multipoint LOD Score")
  abline(v = qtl_cm, col = "red", lty = 2, lwd = 1.5)
  abline(h = 0, col = "grey70", lty = 3)
  legend("topright", "True QTL", col = "red", lty = 2, cex = 0.8)
}

# Panel 2: Multipoint NPL
if (!is.null(scan_df)) {
  plot(scan_df$position, scan_df$npl_score, type = "l", lwd = 2,
       col = "darkorange",
       xlab = "Position (cM)", ylab = "NPL Score",
       main = "Multipoint NPL Score")
  abline(v = qtl_cm, col = "red", lty = 2, lwd = 1.5)
  abline(h = 0, col = "grey70", lty = 3)
}

# Panel 3: Single-point LOD
if (!is.null(sp_df)) {
  n_sp <- nrow(sp_df)
  marker_labels <- if ("marker" %in% names(sp_df)) sp_df$marker else paste0("m", 1:n_sp)
  barplot(sp_df$lod_score, names.arg = marker_labels,
          col = "steelblue", main = "Single-Point LOD",
          ylab = "LOD Score", las = 2, cex.names = 0.8)
  # Mark QTL-adjacent marker
  abline(h = 0, col = "grey70", lty = 3)
}

# Panel 4: Information content
if (!is.null(scan_df)) {
  plot(scan_df$position, scan_df$information, type = "l", lwd = 2,
       col = "#2ca02c",
       xlab = "Position (cM)", ylab = "Information Content",
       main = "Information Content", ylim = c(0, 1))
  abline(v = qtl_cm, col = "red", lty = 2, lwd = 1.5)
}

# Panel 5: Haseman-Elston LOD
if (!is.null(he_df)) {
  plot(he_df$position, he_df$lod, type = "l", lwd = 2,
       col = "#9467bd",
       xlab = "Position (cM)", ylab = "LOD Score",
       main = "Haseman-Elston QTL LOD")
  abline(v = qtl_cm, col = "red", lty = 2, lwd = 1.5)
  abline(h = 0, col = "grey70", lty = 3)
} else {
  plot.new()
  text(0.5, 0.5, "Haseman-Elston\nnot available", cex = 1.2)
}

# Panel 6: Variance Components LOD
if (!is.null(vc_df)) {
  plot(vc_df$position, vc_df$lod, type = "l", lwd = 2,
       col = "#d62728",
       xlab = "Position (cM)", ylab = "LOD Score",
       main = "Variance Components QTL LOD")
  abline(v = qtl_cm, col = "red", lty = 2, lwd = 1.5)
  abline(h = 0, col = "grey70", lty = 3)
} else {
  plot.new()
  text(0.5, 0.5, "Variance Components\nnot available", cex = 1.2)
}

dev.off()
cat(sprintf("\nPlot saved to %s\n", out_pdf))

# Cleanup
unlink(workdir, recursive = TRUE)
