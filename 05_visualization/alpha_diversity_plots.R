# Descriptive visualization of validated alpha-diversity outputs.
# Input: alpha_metrics.csv produced by alpha_diversity.R (v02).
plot_alpha <- function(input, output, seed = 2026L) {
  if (!requireNamespace('ggplot2', quietly = TRUE)) stop('Install ggplot2.')
  if (!file.exists(input)) stop('Input CSV not found.')
  if (file.exists(output)) stop('Output already exists; choose a new directory.')
  d <- read.csv(input, row.names = 1, check.names = FALSE)
  metrics <- c('Observed', 'Shannon', 'Faith_PD')
  required <- c('host', 'niche', metrics)
  stopifnot(nrow(d) > 0, all(required %in% names(d)),
            !anyDuplicated(rownames(d)), all(complete.cases(d[, required])),
            setequal(d$niche, c('Endophytic', 'Epiphytic')),
            all(nzchar(trimws(d$host))),
            all(vapply(d[metrics], is.numeric, logical(1))),
            all(is.finite(as.matrix(d[metrics]))), all(as.matrix(d[metrics]) >= 0))
  d$niche <- factor(d$niche, levels = c('Endophytic', 'Epiphytic'))
  d$host <- factor(d$host, levels = sort(unique(d$host)))
  labels <- c(Observed = 'Observed ASV richness', Shannon = 'Shannon diversity',
              Faith_PD = 'Faith phylogenetic diversity')
  long <- do.call(rbind, lapply(metrics, function(m) {
    data.frame(sample = rownames(d), host = d$host, niche = d$niche,
               metric = m, value = d[[m]])
  }))
  long$metric <- factor(long$metric, levels = metrics, labels = unname(labels))
  p <- ggplot2::ggplot(long, ggplot2::aes(host, value, fill = niche)) +
    ggplot2::geom_boxplot(width = 0.65, outlier.shape = NA, alpha = 0.65) +
    ggplot2::geom_point(ggplot2::aes(colour = niche),
      position = ggplot2::position_jitter(width = 0.13, height = 0, seed = seed),
      size = 1.5, alpha = 0.7, show.legend = FALSE) +
    ggplot2::facet_grid(metric ~ niche, scales = 'free_y') +
    ggplot2::scale_fill_manual(values = c(Endophytic = '#0072B2', Epiphytic = '#D55E00')) +
    ggplot2::scale_colour_manual(values = c(Endophytic = '#0072B2', Epiphytic = '#D55E00')) +
    ggplot2::labs(x = NULL, y = NULL, caption = 'Points represent individual samples; boxplots are descriptive.') +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = 'none', axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                   panel.grid.minor = ggplot2::element_blank())
  dir.create(output, recursive = TRUE)
  stopifnot(dir.exists(output))
  ggplot2::ggsave(file.path(output, 'alpha_diversity.pdf'), p, width = 10, height = 9)
  ggplot2::ggsave(file.path(output, 'alpha_diversity.png'), p, width = 10, height = 9, dpi = 300)
  counts <- as.data.frame(table(host = d$host, niche = d$niche))
  write.csv(counts, file.path(output, 'group_sample_sizes.csv'), row.names = FALSE)
  capture.output(list(input_md5 = tools::md5sum(input), jitter_seed = seed,
    note = 'Descriptive plots only; no new inference.'), sessionInfo(),
    file = file.path(output, 'provenance.txt'))
  invisible(p)
}
