#!/usr/bin/env Rscript
# Simulate haploid yeast cross data, fit HMM, visualize observed vs inferred

library(rgenehunter)

set.seed(42)

# --- Simulation parameters ---
n_progeny <- 100
n_markers <- 200
theta     <- 0.02     # recombination fraction per interval
missing_rate <- 0.20
error_rate   <- 0.005

# Simulate cross (alleles coded 1/2 internally)
sim <- gh_simulate_cross(
  n_progeny  = n_progeny,
  n_markers  = n_markers,
  n_alleles  = 2,
  theta      = theta,
  error_rate = error_rate,
  missing_rate = missing_rate
)

# --- Fit the haploid HMM ---
fit <- gh_haploid_hmm(
  progeny       = sim$progeny,
  parent_geno   = sim$parent_geno,
  phase_known   = TRUE,
  error_rate    = error_rate,
  estimate_theta = TRUE
)

print(fit)

# --- Visualization for a single progeny ---
# Pick progeny 1
idx <- 1

# Map alleles: parent A's allele at each marker -> 0, parent B's -> 1
hap_a <- sim$parent_geno[1, ]
hap_b <- sim$parent_geno[2, ]

obs_raw  <- sim$progeny[idx, ]
truth    <- sim$true_haplotypes[idx, ]  # 1 = hap A, 2 = hap B
viterbi  <- fit$viterbi[idx, ]          # 1 = hap A, 2 = hap B
post_a   <- fit$posterior_a[idx, ]      # P(haplotype A)

# Convert to 0/1: 0 = parent A, 1 = parent B
obs_01 <- ifelse(obs_raw == 0, NA,
           ifelse(obs_raw == hap_a, 0, 1))
truth_01   <- ifelse(truth == 1, 0, 1)
viterbi_01 <- ifelse(viterbi == 1, 0, 1)

markers <- seq_len(n_markers)

# --- Plot ---
pdf("yeast_hmm_demo.pdf", width = 10, height = 6)

par(mar = c(4, 4, 3, 1))
layout(matrix(1:3, ncol = 1), heights = c(3, 3, 2))

# Panel 1: Observed genotypes
par(mar = c(1, 4, 3, 1))
plot(markers, rep(0.5, n_markers), type = "n",
     ylim = c(-0.3, 1.3), xaxt = "n", yaxt = "n",
     xlab = "", ylab = "Observed",
     main = sprintf("Progeny %d: observed genotypes vs HMM inference  (%d%% missing)",
                    idx, round(missing_rate * 100)))

# Shade true haplotype blocks in background
rle_truth <- rle(truth_01)
ends   <- cumsum(rle_truth$lengths)
starts <- c(1, ends[-length(ends)] + 1)
for (j in seq_along(rle_truth$values)) {
  col <- if (rle_truth$values[j] == 0) "#3182bd30" else "#e6550d30"
  rect(starts[j] - 0.5, -0.4, ends[j] + 0.5, 1.4, col = col, border = NA)
}

# Plot observed points
obs_present <- !is.na(obs_01)
points(markers[obs_present], obs_01[obs_present],
       pch = "|", cex = 0.6,
       col = ifelse(obs_01[obs_present] == 0, "#3182bd", "#e6550d"))
# Mark missing positions
miss <- is.na(obs_01)
points(markers[miss], rep(0.5, sum(miss)), pch = ".", col = "grey70", cex = 0.5)

axis(2, at = c(0, 1), labels = c("A (0)", "B (1)"), las = 1, cex.axis = 0.8)
legend("topright",
       legend = c("Parent A (0)", "Parent B (1)", "Missing"),
       col = c("#3182bd", "#e6550d", "grey70"),
       pch = c("|", "|", "."), pt.cex = c(1.2, 1.2, 2),
       bg = "white", cex = 0.7)

# Panel 2: HMM posterior + Viterbi
par(mar = c(1, 4, 1, 1))
plot(markers, 1 - post_a, type = "n",
     ylim = c(-0.15, 1.15), xaxt = "n", yaxt = "n",
     xlab = "", ylab = "P(Parent B)")

# Shade true haplotype blocks
for (j in seq_along(rle_truth$values)) {
  col <- if (rle_truth$values[j] == 0) "#3182bd30" else "#e6550d30"
  rect(starts[j] - 0.5, -0.2, ends[j] + 0.5, 1.2, col = col, border = NA)
}

# Posterior probability line
lines(markers, 1 - post_a, col = "black", lwd = 1.5)
# Viterbi path as step function
lines(markers, viterbi_01, col = "#d62728", lwd = 1.5, lty = 2)

abline(h = 0.5, col = "grey50", lty = 3)
axis(2, at = c(0, 0.5, 1), las = 1, cex.axis = 0.8)
legend("topright",
       legend = c("P(Parent B) posterior", "Viterbi path", "True haplotype (shading)"),
       col = c("black", "#d62728", NA),
       lty = c(1, 2, NA), lwd = c(1.5, 1.5, NA),
       fill = c(NA, NA, "#e6550d30"),
       border = c(NA, NA, "grey50"),
       bg = "white", cex = 0.7)

# Panel 3: Concordance summary
par(mar = c(4, 4, 1, 1))
# Where observed & not missing, check if Viterbi matches truth
obs_ok <- obs_present
viterbi_correct <- viterbi_01 == truth_01

# Color each marker by concordance with truth
marker_col <- rep("grey80", n_markers)
marker_col[viterbi_correct]  <- "#2ca02c"  # correct
marker_col[!viterbi_correct] <- "#d62728"  # error

barplot(rep(1, n_markers), col = marker_col, border = NA,
        space = 0, yaxt = "n", xlab = "Marker index",
        ylab = "")
mtext("Viterbi vs truth", side = 2, line = 1, cex = 0.8)

acc <- mean(viterbi_correct) * 100
n_xo_true <- sum(abs(diff(truth_01)) > 0)
n_xo_vit  <- sum(abs(diff(viterbi_01)) > 0)
legend("bottomright",
       legend = c(sprintf("Correct (%.1f%%)", acc),
                  "Error",
                  sprintf("True crossovers: %d, Viterbi: %d", n_xo_true, n_xo_vit)),
       fill = c("#2ca02c", "#d62728", NA),
       border = c("grey50", "grey50", NA),
       bg = "white", cex = 0.7)

dev.off()
cat("Wrote yeast_hmm_demo.pdf\n")

# Also print overall accuracy across all progeny
all_correct <- sum(fit$viterbi == sim$true_haplotypes)
all_total   <- length(fit$viterbi)
cat(sprintf("Overall Viterbi accuracy: %.1f%% (%d / %d)\n",
            all_correct / all_total * 100, all_correct, all_total))
