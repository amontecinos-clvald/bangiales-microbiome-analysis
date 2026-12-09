# Visualize archived adjusted R-squared fractions; no new inference.
plot_varpart <- function(input, output) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2.")
  if (!file.exists(input)) stop("Input not found.")
  if (file.exists(output)) stop("Output already exists.")
  q <- readRDS(input)
  niches <- c("Endophytic", "Epiphytic")
  keys <- c("host_pure", "environment_pure", "shared", "residual")
  stopifnot(setequal(names(q), niches))
  d <- do.call(rbind, lapply(niches, function(n) {
    x <- q[[n]]$fractions
    stopifnot(is.numeric(x), length(x) == 4L,
              setequal(names(x), keys), all(is.finite(x)),
              abs(sum(x) - 1) < 1e-6)
    data.frame(niche = n, fraction = keys,
               adjusted_R2 = unname(x[keys]))
  }))
  d$percent <- 100 * d$adjusted_R2
  d$niche <- factor(d$niche, levels = niches)
  d$fraction <- factor(d$fraction, levels = keys,
    labels = c("Pure host", "Pure environment", "Shared", "Residual"))
  p <- ggplot2::ggplot(d, ggplot2::aes(fraction, percent, fill = niche)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = .8),
                      width = .7) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", percent),
                       vjust = ifelse(percent < 0, 1.4, -.4)),
                       position = ggplot2::position_dodge(width = .8),
                       size = 3.4) +
    ggplot2::scale_fill_manual(values = c(Endophytic = "#0072B2",
                                         Epiphytic = "#D55E00")) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.08,.12))) +
    ggplot2::labs(x = NULL, y = "Adjusted R-squared fraction (%)",
      fill = "Compartment",
      caption = "Hellinger-based variation partitioning. Negative fractions retained; no new inference.") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_text(hjust = 0, size = 9))
  dir.create(output, recursive = TRUE)
  stopifnot(dir.exists(output))
  ggplot2::ggsave(file.path(output, "variation_partitioning.pdf"), p,
                  width = 10, height = 6)
  ggplot2::ggsave(file.path(output, "variation_partitioning.png"), p,
                  width = 10, height = 6, dpi = 300)
  write.csv(d, file.path(output, "variation_fractions.csv"), row.names = FALSE)
  audit <- data.frame(niche = niches,
    sum_fractions = vapply(niches, function(n) sum(q[[n]]$fractions), numeric(1)),
    passed = TRUE)
  write.csv(audit, file.path(output, "variation_audit.csv"), row.names = FALSE)
  capture.output(list(input_md5 = tools::md5sum(input),
    method = "Archived adjusted R2; negative fractions retained"),
    sessionInfo(), file = file.path(output, "provenance.txt"))
  invisible(list(plot = p, fractions = d, audit = audit))
}
