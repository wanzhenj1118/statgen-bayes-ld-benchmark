#' Plotting Utilities for LD-Mismatch Benchmark Results
#'
#' Uses `ggplot2` when available and gracefully falls back to clean base-R PDF
#' graphics so figures can always be generated without external dependencies.

plot_ld_mismatch_results <- function(df, out_pdf = "results/ld_mismatch_benchmark.pdf") {
  dir.create(dirname(out_pdf), showWarnings = FALSE, recursive = TRUE)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p1 <- ggplot2::ggplot(
      df,
      ggplot2::aes(x = factor(lambda), y = r2_test, fill = setting)
    ) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.65) +
      ggplot2::labs(
        title = "Out-of-Sample PRS Accuracy (R^2) Under LD Mismatch & Ridge Shrinkage",
        x = expression("LD Ridge Regularization " * lambda),
        y = expression("Held-Out Test " * R^2),
        fill = "LD Reference"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::scale_fill_brewer(palette = "Set2")

    ggplot2::ggsave(out_pdf, plot = p1, width = 8, height = 5)
    message("Saved ggplot2 figure to: ", out_pdf)
    return(invisible(out_pdf))
  }

  # Clean base-R fallback
  pdf(out_pdf, width = 8, height = 5)
  par(mar = c(5, 4.5, 3.5, 1.5))
  cols <- ifelse(df$diverged, "#B91C1C", "#51247A")
  bp <- barplot(
    df$r2_test,
    names.arg = paste0(df$setting, "\n(lam=", df$lambda, ")"),
    col = cols,
    border = NA,
    ylim = c(0, max(0.5, max(df$r2_test, na.rm = TRUE) * 1.25)),
    ylab = expression("Held-Out Test " * R^2),
    main = "SBayesR Summary-Stat Gibbs: LD Mismatch vs Ridge Shrinkage",
    las = 1,
    cex.names = 0.78
  )
  text(bp, df$r2_test + 0.015, labels = sprintf("%.3f", df$r2_test), cex = 0.85, font = 2)
  legend(
    "topright",
    legend = c("Converged", "Diverged (RSS <= 0 or cap hit)"),
    fill = c("#51247A", "#B91C1C"),
    bty = "n",
    cex = 0.9
  )
  dev.off()
  message("Saved base-R figure to: ", out_pdf)
  invisible(out_pdf)
}
