#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Simulate a toy RCT in which PRS track a fine-scale ancestry gradient that
# exists *within* a single continental-ancestry group (e.g., a north-south
# gradient among individuals of European ancestry).
#
# Two outcome scenarios are written:
#   Y_ancestry.txt : treatment effect varies with ancestry (PC1) only.
#                    The PRS carry NO causal effect-modifying signal, but are
#                    correlated with PC1, so an unadjusted PES x T test is
#                    confounded by ancestry.
#   Y_genetic.txt  : treatment effect varies with ancestry (PC1) AND with a
#                    genetic component of PRS1 that is independent of ancestry.
#                    A PC-adjusted analysis should still detect PES x T.
#
# Usage (from the repository root):
#   Rscript vignettes/simulate_ancestry_example.R example_data/ancestry_example
# -----------------------------------------------------------------------------

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "example_data/ancestry_example"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(2026)
n     <- 2000   # trial participants, all of (say) European ancestry
n_pc  <- 10     # number of genetic PCs provided to M-learner
n_prs <- 6      # number of PRS used to build the PES

# --- Genetic PCs computed within the trial sample -----------------------------
# PC1 is a real within-European ancestry gradient; PC2..PC10 are included
# as they would be in practice, but carry no signal here.
PCs <- matrix(rnorm(n * n_pc), n, n_pc, dimnames = list(NULL, paste0("PC", 1:n_pc)))
ancestry <- PCs[, "PC1"]

# --- PRS: residual population stratification makes every PRS track PC1 -------
g   <- matrix(rnorm(n * n_prs), n, n_prs)          # ancestry-independent genetic signal
prs <- 0.6 * ancestry + g                          # corr(PRS, PC1) ~ 0.5
colnames(prs) <- paste0("PRS", 1:n_prs)

# --- Randomized treatment -----------------------------------------------------
D <- rbinom(n, 1, 0.5)

# --- Outcomes -----------------------------------------------------------------
# Ancestry also has a main effect on the outcome (e.g., through environment).
base <- 0.5 * ancestry + 0.3 * prs[, "PRS2"]

# Scenario 1: effect modification by ancestry only (no genetic HTE)
tau_anc <- 1 + 0.5 * ancestry
Y_anc   <- base + D * tau_anc + rnorm(n)

# Scenario 2: effect modification by ancestry AND by genetics (g[,1])
tau_gen <- 1 + 0.5 * ancestry + 0.5 * g[, 1]
Y_gen   <- base + D * tau_gen + rnorm(n)

# --- Write inputs in M-learner format (header row, one individual per row,
#     identical row order across files) --------------------------------------
w <- function(x, f) write.table(x, file.path(out_dir, f), sep = "\t",
                                quote = FALSE, row.names = FALSE)
w(data.frame(treatment = D),              "D.txt")
w(round(prs, 5),                          "prs.txt")
w(round(PCs, 5),                          "pcs.txt")
w(data.frame(Y = round(Y_anc, 5)),        "Y_ancestry.txt")
w(data.frame(Y = round(Y_gen, 5)),        "Y_genetic.txt")

cat("Wrote example data to", out_dir, "\n")
cat(sprintf("corr(PRS1, PC1) = %.2f\n", cor(prs[, 1], ancestry)))
