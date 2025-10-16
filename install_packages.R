#!/usr/bin/env Rscript
# ============================================================================
# Package Installation Script
# ============================================================================
# This script installs all required packages for the survival analysis
# mathematical equivalence demonstrations.
#
# Run this once before running any of the demo scripts.
# ============================================================================

cat("\n==========================================================\n")
cat("Installing Required Packages for Survival Analysis Demos\n")
cat("==========================================================\n\n")

# List of required packages
required_packages <- c(
  "survival",      # Cox models, conditional logit, survSplit
  "ggplot2",       # Visualization
  "gridExtra",     # Multi-panel plots
  "dplyr",         # Data manipulation
  "tidyr",         # Data reshaping
  "broom"          # Tidy model output
)

# Function to install and load packages
install_if_needed <- function(package) {
  if (!require(package, character.only = TRUE, quietly = TRUE)) {
    cat(sprintf("Installing %s...\n", package))
    install.packages(package, repos = "https://cloud.r-project.org/")
    library(package, character.only = TRUE)
    cat(sprintf("  %s installed and loaded successfully.\n", package))
  } else {
    cat(sprintf("  %s already installed.\n", package))
  }
}

# Install all required packages
for (pkg in required_packages) {
  install_if_needed(pkg)
}

cat("\n==========================================================\n")
cat("All packages installed successfully!\n")
cat("==========================================================\n\n")
cat("You can now run the demonstration scripts:\n")
cat("  - demo_cox_vs_clogit.R\n")
cat("  - demo_cox_vs_piecewise.R\n")
cat("  - demo_logistic_vs_survival.R\n")
cat("  - run_all_demos.R (runs all three)\n\n")
