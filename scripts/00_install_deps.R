#!/usr/bin/env Rscript
#' Install required CRAN packages for Rcpp compilation and plotting
#' (and print instructions for installing official SBayesRC from GitHub)

cran_pkgs <- c("Rcpp", "data.table", "ggplot2")
missing_pkgs <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0L) {
  message("Installing missing CRAN packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
} else {
  message("All required CRAN packages are already installed: ", paste(cran_pkgs, collapse = ", "))
}

message("\nOptional (Phase 3 real-data comparison against Dr Jian Zeng's official SBayesRC):")
message("  install.packages('remotes')")
message("  remotes::install_github('zhilizheng/SBayesRC')")
