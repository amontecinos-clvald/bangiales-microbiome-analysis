# Descriptive ordination of audited distances and archived capscale models.
plot_ordination <- function(input, endo_model, epi_model, output) {
  for (pkg in c('vegan', 'ggplot2')) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop('Install ', pkg)
  }
  paths <- c(input, endo_model, epi_model)
  stopifnot(all(file.exists(paths)), !file.exists(output))
  q <- readRDS(input)
  niches <- c('Endophytic', 'Epiphytic')
  models <- setNames(lapply(paths[-1], readRDS), niches)
  stopifnot(setequal(names(q), niches))
  coordinates <- list(); eigenvalues <- list(); audit <- list()
  for (n in niches) {
    d <- q[[n]]$distance
    m <- q[[n]]$metadata
    fit <- models[[n]]
    ids <- attr(d, 'Labels')
    stopifnot(inherits(d, 'dist'), attr(d, 'method') == 'bray',
              length(ids) == 62L, !anyDuplicated(ids),
              all(is.finite(d)), all(d >= 0 & d <= 1),
              setequal(ids, rownames(m)), inherits(fit, 'capscale'))
    m <- m[ids, , drop = FALSE]
    stopifnot(all(c('host','site','season','niche') %in% names(m)),
              all(complete.cases(m[, c('host','site','season','niche')])),
              all(m$niche == n))
    # Uncorrected PCoA: retain negative eigenvalues in the audit.
    pc <- stats::cmdscale(d, k = 2, eig = TRUE)
    sc <- vegan::scores(fit, display = 'sites', choices = 1:2, scaling = 2)
    stopifnot(setequal(rownames(sc), ids), !anyDuplicated(rownames(sc)),
              ncol(sc) == 2L, ncol(pc$points) == 2L)
    ev <- vegan::eigenvals(fit, model = 'constrained')
    for (method in c('PCoA','dbRDA')) {
      s <- if (method == 'PCoA') pc$points else sc
      s <- s[ids, , drop = FALSE]
      stopifnot(all(is.finite(s)))
      key <- paste(n, method, sep = '_')
      coordinates[[key]] <- data.frame(sample_id = ids, niche = n,
        host = m$host, site = m$site, season = m$season,
        method = method, Axis1 = s[,1], Axis2 = s[,2])
      e <- if (method == 'PCoA') pc$eig else ev
      eigenvalues[[key]] <- data.frame(niche = n, method = method,
        axis = seq_along(e), eigenvalue = as.numeric(e))
    }
    audit[[n]] <- data.frame(niche = n, samples = length(ids),
      same_model_ids = TRUE, same_model_order = identical(rownames(sc), ids),
      negative_eigenvalue_fraction = sum(abs(pc$eig[pc$eig < 0])) / sum(abs(pc$eig)),
      model_distance_equivalence_verified = FALSE)
  }
  dat <- do.call(rbind, coordinates)
  dat$niche <- factor(dat$niche, levels = niches)
  dir.create(output, recursive = TRUE)
  stopifnot(dir.exists(output))
  plots <- list()
  for (method in c('PCoA','dbRDA')) {
    p <- ggplot2::ggplot(dat[dat$method == method, ],
      ggplot2::aes(Axis1, Axis2, colour = host, shape = site)) +
      ggplot2::geom_hline(yintercept = 0, colour = 'grey85') +
      ggplot2::geom_vline(xintercept = 0, colour = 'grey85') +
      ggplot2::geom_point(size = 2.6, alpha = .85) +
      ggplot2::facet_wrap(~niche, scales = 'free') +
      ggplot2::scale_colour_manual(values = c('#0072B2','#D55E00','#009E73','#CC79A7')) +
      ggplot2::labs(x = if (method == 'PCoA') 'PCoA 1' else 'CAP 1',
        y = if (method == 'PCoA') 'PCoA 2' else 'CAP 2', colour = 'Host', shape = 'Site',
        caption = 'Separate ordinations; axes are not directly comparable between compartments.') +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(legend.position = 'bottom', panel.grid = ggplot2::element_blank())
    plots[[method]] <- p
    for (ext in c('pdf','png')) ggplot2::ggsave(file.path(output, paste0(tolower(method), '.', ext)), p, width = 11, height = 6, dpi = 300)
  }
  write.csv(dat, file.path(output,'ordination_coordinates.csv'), row.names = FALSE)
  write.csv(do.call(rbind,eigenvalues), file.path(output,'eigenvalues.csv'), row.names = FALSE)
  write.csv(do.call(rbind,audit), file.path(output,'ordination_audit.csv'), row.names = FALSE)
  capture.output(list(input_md5 = tools::md5sum(paths), pcoa = 'Uncorrected classical MDS',
    dbrda = 'Archived capscale site scores, scaling 2; distance equivalence not established',
    note = 'No new permutation tests or constrained model fits.'), sessionInfo(),
    file = file.path(output,'provenance.txt'))
  invisible(plots)
}
