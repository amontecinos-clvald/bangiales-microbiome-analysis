
# ============================================================
# BANGIALES MICROBIOME ANALYSIS
# Synthetic results visualization module
# Version 02
#
# Figure 1: Alpha diversity
# Figure 2: Bray-Curtis PCoA
# Figure 3: Marginal PERMANOVA effect sizes
# Figure 4: Variation partitioning
# Figure 5: Family-level indicator associations
#
# Input: validated synthetic pipeline outputs
# Output: PNG and vector PDF figures
# ============================================================

plot_synthetic_results <- function(
    input_dir = "outputs/synthetic_demo_v01",
    output_dir = file.path(input_dir, "05_figures"),
    dpi = 300L
) {

  # ----------------------------------------------------------
  # 1. Dependencies
  # ----------------------------------------------------------

  packages <- c(
    "ggplot2",
    "patchwork",
    "dplyr",
    "tidyr",
    "vegan",
    "scales"
  )

  missing_packages <- packages[
    !vapply(
      packages,
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  ]

  if (length(missing_packages) > 0L) {
    stop(
      "Missing packages: ",
      paste(missing_packages, collapse = ", ")
    )
  }

  stopifnot(
    is.numeric(dpi),
    length(dpi) == 1L,
    is.finite(dpi),
    dpi > 0
  )

  # ----------------------------------------------------------
  # 2. Input files
  # ----------------------------------------------------------

  input_files <- c(
    alpha = file.path(
      input_dir,
      "02_alpha",
      "alpha_results.rds"
    ),
    beta = file.path(
      input_dir,
      "03_beta",
      "q1_results.rds"
    ),
    indval = file.path(
      input_dir,
      "04_indval",
      "indval_results.rds"
    )
  )

  if (!all(file.exists(input_files))) {
    stop(
      "Missing input files: ",
      paste(
        input_files[!file.exists(input_files)],
        collapse = ", "
      )
    )
  }

  alpha <- readRDS(input_files["alpha"])
  beta <- readRDS(input_files["beta"])
  indval <- readRDS(input_files["indval"])

  compartments <- c(
    "Endophytic",
    "Epiphytic"
  )

  hosts <- paste0("Host_", 1:4)

  stopifnot(
    all(compartments %in% names(beta)),
    all(
      c(
        "Family_Endophytic",
        "Family_Epiphytic"
      ) %in% names(indval)
    )
  )

  # ----------------------------------------------------------
  # 3. Shared graphical configuration
  # ----------------------------------------------------------

  host_colors <- c(
    Host_1 = "#0072B2",
    Host_2 = "#D55E00",
    Host_3 = "#009E73",
    Host_4 = "#CC79A7"
  )

  compartment_colors <- c(
    Endophytic = "#0072B2",
    Epiphytic = "#D55E00"
  )

  host_labels <- setNames(
    paste("Host", 1:4),
    hosts
  )

  scientific_theme <- ggplot2::theme_bw(
    base_size = 12
  ) +

    ggplot2::theme(

      panel.grid.major =
        ggplot2::element_line(
          colour = "grey92",
          linewidth = 0.3
        ),

      panel.grid.minor =
        ggplot2::element_blank(),

      panel.border =
        ggplot2::element_rect(
          colour = "grey35",
          linewidth = 0.5
        ),

      strip.background =
        ggplot2::element_rect(
          fill = "grey95",
          colour = "grey50"
        ),

      strip.text =
        ggplot2::element_text(
          face = "bold"
        ),

      plot.title =
        ggplot2::element_text(
          face = "bold",
          size = 15
        ),

      plot.subtitle =
        ggplot2::element_text(
          colour = "grey35",
          size = 10
        ),

      plot.caption =
        ggplot2::element_text(
          colour = "grey40",
          size = 9,
          hjust = 0
        ),

      legend.position = "bottom",

      axis.title =
        ggplot2::element_text(
          face = "bold"
        )
    )

  plots <- list()
  plot_data <- list()

  # ----------------------------------------------------------
  # 4. Figure 1: Alpha diversity
  # ----------------------------------------------------------

  cat("\n[1/5] Plotting alpha diversity\n")

  alpha_data <- as.data.frame(
    alpha$metrics
  )

  metrics <- c(
    "Observed",
    "Shannon",
    "Faith_PD"
  )

  stopifnot(
    all(
      c("niche", "host", metrics) %in%
        names(alpha_data)
    ),
    all(alpha_data$host %in% hosts),
    all(alpha_data$niche %in% compartments),
    all(
      startsWith(
        rownames(alpha_data),
        "SYN_"
      )
    ),
    all(
      is.finite(
        as.matrix(alpha_data[, metrics])
      )
    )
  )

  alpha_data$SampleID <- rownames(
    alpha_data
  )

  alpha_long <- tidyr::pivot_longer(
    alpha_data,
    cols = dplyr::all_of(metrics),
    names_to = "Metric",
    values_to = "Value"
  )

  alpha_long$Metric <- factor(
    alpha_long$Metric,
    levels = metrics,
    labels = c(
      "Observed ASVs",
      "Shannon diversity",
      "Faith's PD"
    )
  )

  alpha_long$niche <- factor(
    alpha_long$niche,
    levels = compartments
  )

  alpha_long$host <- factor(
    alpha_long$host,
    levels = hosts
  )

  stopifnot(
    nrow(alpha_long) ==
      nrow(alpha_data) * length(metrics)
  )

  plots$alpha <- ggplot2::ggplot(

    alpha_long,

    ggplot2::aes(
      x = host,
      y = Value,
      fill = host
    )

  ) +

    ggplot2::geom_boxplot(
      width = 0.65,
      alpha = 0.65,
      outlier.shape = NA,
      linewidth = 0.45
    ) +

    ggplot2::geom_point(
      position = ggplot2::position_jitter(
        width = 0.12,
        height = 0,
        seed = 2026L
      ),
      size = 1.2,
      alpha = 0.55
    ) +

    ggplot2::facet_grid(
      Metric ~ niche,
      scales = "free_y"
    ) +

    ggplot2::scale_fill_manual(
      values = host_colors,
      labels = host_labels
    ) +

    ggplot2::scale_x_discrete(
      labels = host_labels
    ) +

    ggplot2::labs(
      title = "Microbiome alpha diversity",
      subtitle = "Synthetic microbiome dataset",
      x = "Host",
      y = "Diversity metric",
      caption = paste(
        "Boxplots show medians and interquartile ranges.",
        "Points represent individual synthetic samples."
      )
    ) +

    scientific_theme +

    ggplot2::theme(
      legend.position = "none"
    )

  plot_data$alpha <- alpha_long

  # ----------------------------------------------------------
  # 5. Figure 2: Principal coordinates analysis
  # ----------------------------------------------------------

  cat("\n[2/5] Plotting Bray-Curtis PCoA\n")

  pcoa_plots <- list()
  pcoa_data <- list()
  pcoa_audit <- list()

  for (comp in compartments) {

    result <- beta[[comp]]

    distance <- result[["bray"]]

    metadata <- as.data.frame(
      result$metadata
    )

    ids <- attr(
      distance,
      "Labels"
    )

    stopifnot(
      inherits(distance, "dist"),
      !anyDuplicated(ids),
      setequal(ids, rownames(metadata)),
      all(startsWith(ids, "SYN_")),
      all(metadata$host %in% hosts),
      all(metadata$niche == comp)
    )

    metadata <- metadata[
      ids,
      ,
      drop = FALSE
    ]

    # Lingoes correction for non-Euclidean distances.

    ordination <- vegan::wcmdscale(
      distance,
      k = 2,
      eig = TRUE,
      add = "lingoes"
    )

    coordinates <- as.data.frame(
      ordination$points
    )

    colnames(coordinates) <- c(
      "PCoA1",
      "PCoA2"
    )

    stopifnot(
      identical(
        rownames(coordinates),
        rownames(metadata)
      ),
      all(
        is.finite(
          as.matrix(coordinates)
        )
      )
    )

    positive_eigenvalues <-
      ordination$eig[
        ordination$eig > 0
      ]

    explained <- 100 *
      ordination$eig[1:2] /
      sum(positive_eigenvalues)

    stopifnot(
      length(explained) == 2L,
      all(is.finite(explained)),
      all(explained > 0),
      sum(explained) <= 100 + 1e-8
    )

    coordinates$SampleID <-
      rownames(coordinates)

    coordinates$host <- factor(
      metadata$host,
      levels = hosts
    )

    coordinates$site <- metadata$site
    coordinates$season <- metadata$season
    coordinates$niche <- comp

    pcoa_plots[[comp]] <-

      ggplot2::ggplot(

        coordinates,

        ggplot2::aes(
          x = PCoA1,
          y = PCoA2,
          colour = host,
          shape = site
        )

      ) +

      ggplot2::geom_hline(
        yintercept = 0,
        colour = "grey80",
        linewidth = 0.3
      ) +

      ggplot2::geom_vline(
        xintercept = 0,
        colour = "grey80",
        linewidth = 0.3
      ) +

      ggplot2::geom_point(
        size = 3,
        alpha = 0.85
      ) +

      ggplot2::scale_colour_manual(
        values = host_colors,
        labels = host_labels
      ) +

      ggplot2::coord_equal() +

      ggplot2::labs(
        title = comp,
        x = sprintf(
          "PCoA 1 (%.1f%%)",
          explained[1]
        ),
        y = sprintf(
          "PCoA 2 (%.1f%%)",
          explained[2]
        ),
        colour = "Host",
        shape = "Site"
      ) +

      ggplot2::guides(
        colour = ggplot2::guide_legend(
          order = 1,
          nrow = 1
        ),
        shape = ggplot2::guide_legend(
          order = 2,
          nrow = 1
        )
      ) +

      scientific_theme +

      ggplot2::theme(
        legend.position = "bottom",
        plot.title = ggplot2::element_text(
          size = 12,
          face = "bold"
        )
      )

    pcoa_data[[comp]] <- coordinates

    pcoa_audit[[comp]] <- data.frame(
      compartment = comp,
      samples = nrow(coordinates),
      correction = "Lingoes",
      additive_constant = ordination$ac,
      PCoA1_percent = explained[1],
      PCoA2_percent = explained[2]
    )
  }

  # Collect legends and explicitly position them below
  # the entire patchwork object.

  plots$pcoa <- (

    patchwork::wrap_plots(
      pcoa_plots,
      ncol = 2,
      guides = "collect"
    ) +

    patchwork::plot_annotation(
      title = "Microbiome community structure",
      subtitle = paste(
        "Bray-Curtis PCoA with Lingoes correction",
        "| Synthetic data"
      ),
      caption = paste(
        "Compartments were ordinated independently.",
        "Axis coordinates are not directly comparable."
      ),
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold",
          size = 15
        ),
        plot.subtitle = ggplot2::element_text(
          size = 10,
          colour = "grey35"
        ),
        plot.caption = ggplot2::element_text(
          size = 9,
          colour = "grey40",
          hjust = 0
        )
      )
    )

  ) &

    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "horizontal"
    )

  plot_data$pcoa <- do.call(
    rbind,
    pcoa_data
  )

  pcoa_audit <- do.call(
    rbind,
    pcoa_audit
  )

  # ----------------------------------------------------------
  # 6. Figure 3: PERMANOVA effect sizes
  # ----------------------------------------------------------

  cat("\n[3/5] Plotting PERMANOVA effects\n")

  factors <- c(
    "host",
    "site",
    "season"
  )

  permanova_data <- do.call(

    rbind,

    lapply(compartments, function(comp) {

      tab <- as.data.frame(
        beta[[comp]]$permanova
      )

      stopifnot(
        all(factors %in% rownames(tab)),
        all(
          c("R2", "Pr(>F)") %in%
            colnames(tab)
        )
      )

      data.frame(
        Compartment = comp,
        Factor = factors,
        R2 = tab[factors, "R2"],
        p_value = tab[factors, "Pr(>F)"]
      )
    })
  )

  stopifnot(
    nrow(permanova_data) == 6L,
    all(is.finite(permanova_data$R2)),
    all(permanova_data$R2 >= 0),
    all(permanova_data$R2 <= 1),
    all(permanova_data$p_value >= 0),
    all(permanova_data$p_value <= 1)
  )

  permanova_data$Factor <- factor(
    permanova_data$Factor,
    levels = factors,
    labels = c(
      "Host",
      "Site",
      "Season"
    )
  )

  permanova_data$Label <- sprintf(
    "%.1f%%",
    100 * permanova_data$R2
  )

  dodge <- ggplot2::position_dodge(
    width = 0.8
  )

  plots$permanova <- ggplot2::ggplot(

    permanova_data,

    ggplot2::aes(
      x = Factor,
      y = R2,
      fill = Compartment
    )

  ) +

    ggplot2::geom_col(
      position = dodge,
      width = 0.7
    ) +

    ggplot2::geom_text(
      ggplot2::aes(
        label = Label
      ),
      position = dodge,
      vjust = -0.5,
      size = 3.5
    ) +

    ggplot2::scale_fill_manual(
      values = compartment_colors
    ) +

    ggplot2::scale_y_continuous(
      labels = scales::label_percent(),
      expand = ggplot2::expansion(
        mult = c(0, 0.18)
      )
    ) +

    ggplot2::labs(
      title = "Marginal PERMANOVA effect sizes",
      subtitle = "Bray-Curtis dissimilarity | Synthetic data",
      x = "Explanatory factor",
      y = expression(R^2),
      fill = "Compartment",
      caption = paste(
        "Marginal effects are conditional on the other",
        "model terms and are not additive."
      )
    ) +

    scientific_theme

  plot_data$permanova <- permanova_data

  # ----------------------------------------------------------
  # 7. Figure 4: Variation partitioning
  # ----------------------------------------------------------

  cat("\n[4/5] Plotting variation partitioning\n")

  fractions <- c(
  "Pure_host",
  "Pure_environment",
  "Shared",
  "Residual"
)

  varpart_data <- do.call(

    rbind,

    lapply(compartments, function(comp) {

            fraction_table <- beta[[comp]][["varpart_table"]]

      stopifnot(
        is.data.frame(fraction_table),
        all(c("Fraction", "Adjusted_R2") %in%
              names(fraction_table)),
        nrow(fraction_table) == 4L,
        !anyDuplicated(fraction_table$Fraction),
        setequal(fraction_table$Fraction, fractions),
        is.numeric(fraction_table$Adjusted_R2)
      )

      values <- stats::setNames(
        fraction_table$Adjusted_R2,
        fraction_table$Fraction
      )

      stopifnot(
        all(fractions %in% names(values)),
        all(is.finite(values)),
        abs(sum(values) - 1) < 1e-8
      )

      data.frame(
        Compartment = comp,
        Fraction = fractions,
        Adjusted_R2 = as.numeric(
          values[fractions]
        )
      )
    })
  )

  varpart_data$Fraction <- factor(
    varpart_data$Fraction,
    levels = rev(fractions),
    labels = rev(
      c(
        "Pure host",
        "Pure environment",
        "Shared",
        "Residual"
      )
    )
  )

  varpart_data$Compartment <- factor(
    varpart_data$Compartment,
    levels = compartments
  )

  stopifnot(
    nrow(varpart_data) == 8L,
    all(is.finite(varpart_data$Adjusted_R2))
  )

  # Exact numerical labels preserve the interpretation
  # of small and negative adjusted fractions.

  varpart_data$Label <- sprintf(
    "%.2f%%",
    100 * varpart_data$Adjusted_R2
  )

  varpart_dodge <- ggplot2::position_dodge(
    width = 0.8
  )

  plots$varpart <- ggplot2::ggplot(

    varpart_data,

    ggplot2::aes(
      x = Fraction,
      y = Adjusted_R2,
      fill = Compartment,
      group = Compartment
    )

  ) +

    ggplot2::geom_hline(
      yintercept = 0,
      colour = "grey35",
      linewidth = 0.5
    ) +

    ggplot2::geom_col(
      position = varpart_dodge,
      width = 0.7
    ) +

    ggplot2::geom_text(
      ggplot2::aes(
        label = Label,
        hjust = ifelse(
          Adjusted_R2 < 0,
          1.15,
          -0.15
        )
      ),
      position = varpart_dodge,
      size = 3.5,
      colour = "grey15"
    ) +

    ggplot2::coord_flip() +

    ggplot2::scale_fill_manual(
      values = compartment_colors
    ) +

    ggplot2::scale_y_continuous(
      labels = scales::label_percent(
        accuracy = 1
      ),
      breaks = seq(0, 1, by = 0.25),
      expand = ggplot2::expansion(
        mult = c(0.12, 0.15)
      )
    ) +

    ggplot2::labs(
      title = "Microbiome variation partitioning",
      subtitle = paste(
        "Hellinger-transformed abundance",
        "| Synthetic data"
      ),
      x = NULL,
      y = expression(Adjusted~R^2),
      fill = "Compartment",
      caption = paste(
        "Negative adjusted fractions are retained.",
        "Environment includes site and season."
      )
    ) +

    scientific_theme

  # Keep the original plot-data schema.

  plot_data$varpart <- varpart_data[
    ,
    c(
      "Compartment",
      "Fraction",
      "Adjusted_R2"
    ),
    drop = FALSE
  ]

  # ----------------------------------------------------------
  # 8. Figure 5: Family indicator associations
  # ----------------------------------------------------------

  cat("\n[5/5] Plotting indicator associations\n")

  host_columns <- paste0(
    "s.",
    hosts
  )

  indicator_data <- do.call(

    rbind,

    lapply(compartments, function(comp) {

      key <- paste0(
        "Family_",
        comp
      )

      tab <- indval[[key]]$table

      required_columns <- c(
        host_columns,
        "feature",
        "stat",
        "p_BH",
        "significant_BH"
      )

      stopifnot(
        all(
          required_columns %in%
            names(tab)
        ),
        all(
          startsWith(
            tab$feature,
            "Synthetic_Family_"
          )
        ),
        all(
          rowSums(
            tab[, host_columns, drop = FALSE]
          ) == 1
        ),
        all(is.finite(tab$stat)),
        all(tab$stat >= 0),
        all(tab$stat <= 1)
      )

      tab$Host <- hosts[
        max.col(
          as.matrix(
            tab[, host_columns, drop = FALSE]
          ),
          ties.method = "first"
        )
      ]

      tab$Compartment <- comp

      tab[
        !is.na(tab$significant_BH) &
          tab$significant_BH,
        ,
        drop = FALSE
      ]
    })
  )

  if (nrow(indicator_data) == 0L) {
    stop(
      "No BH-significant family associations ",
      "available for visualization."
    )
  }

  indicator_data$Family <- sub(
    "Synthetic_Family_",
    "Family ",
    indicator_data$feature
  )

  family_numbers <- as.integer(
    sub(
      "Synthetic_Family_",
      "",
      indicator_data$feature
    )
  )

  stopifnot(
    all(is.finite(family_numbers)),
    all(is.finite(indicator_data$p_BH)),
    all(indicator_data$p_BH >= 0),
    all(indicator_data$p_BH <= 1)
  )

  family_levels <- paste(
    "Family",
    sort(
      unique(family_numbers),
      decreasing = TRUE
    )
  )

  indicator_data$Family <- factor(
    indicator_data$Family,
    levels = family_levels
  )

  indicator_data$Host <- factor(
    indicator_data$Host,
    levels = hosts
  )

  plots$indval <- ggplot2::ggplot(

    indicator_data,

    ggplot2::aes(
      x = Host,
      y = Family,
      size = stat,
      colour = p_BH
    )

  ) +

    ggplot2::geom_point(
      alpha = 0.9
    ) +

    ggplot2::facet_wrap(
      ~ Compartment,
      ncol = 2
    ) +

    ggplot2::scale_x_discrete(
      labels = host_labels,
      drop = FALSE
    ) +

    ggplot2::scale_size_continuous(
      range = c(3, 9),
      limits = c(0, 1)
    ) +

    ggplot2::scale_colour_viridis_c(
      direction = -1,
      option = "D",
      labels = scales::label_number(
        accuracy = 0.001
      )
    ) +

    ggplot2::guides(

      size = ggplot2::guide_legend(
        order = 1,
        nrow = 1
      ),

      colour = ggplot2::guide_colourbar(
        order = 2,
        direction = "horizontal",
        barwidth = grid::unit(7, "cm"),
        barheight = grid::unit(0.4, "cm")
      )
    ) +

    ggplot2::labs(
      title = "Family-level indicator associations",
      subtitle = paste(
        "Benjamini-Hochberg significant associations",
        "| Synthetic data"
      ),
      x = "Associated host",
      y = "Synthetic bacterial family",
      size = "IndVal.g statistic",
      colour = "Adjusted p",
      caption = paste(
        "Only associations significant after",
        "multiple-testing correction are shown."
      )
    ) +

    scientific_theme +

    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "center",
      legend.spacing.y = grid::unit(
        0.2,
        "cm"
      )
    )

  plot_data$indval <- indicator_data

  # ----------------------------------------------------------
  # 9. Export figures
  # ----------------------------------------------------------

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  stopifnot(
    dir.exists(output_dir)
  )

  specifications <- data.frame(

    key = c(
      "alpha",
      "pcoa",
      "permanova",
      "varpart",
      "indval"
    ),

    filename = c(
      "Figure_01_Alpha_diversity",
      "Figure_02_Bray_Curtis_PCoA",
      "Figure_03_PERMANOVA",
      "Figure_04_Variation_partitioning",
      "Figure_05_Indicator_associations"
    ),

    width = c(
      10,
      11,
      8,
      10,
      10
    ),

    height = c(
      9,
      6.5,
      6,
      6,
      8
    ),

    stringsAsFactors = FALSE
  )

  figure_files <- character(0)

  for (i in seq_len(nrow(specifications))) {

    spec <- specifications[i, ]

    for (extension in c("png", "pdf")) {

      filename <- file.path(
        output_dir,
        paste0(
          spec$filename,
          ".",
          extension
        )
      )

      ggplot2::ggsave(
        filename = filename,
        plot = plots[[spec$key]],
        width = spec$width,
        height = spec$height,
        units = "in",
        dpi = dpi,
        bg = "white"
      )

      figure_files <- c(
        figure_files,
        filename
      )
    }
  }

  # ----------------------------------------------------------
  # 10. Computational audit
  # ----------------------------------------------------------

  figure_audit <- data.frame(

    File = basename(figure_files),

    Format = tools::file_ext(
      figure_files
    ),

    Size_KB = round(
      file.info(figure_files)$size / 1024,
      2
    ),

    Exists = file.exists(
      figure_files
    ),

    stringsAsFactors = FALSE
  )

  stopifnot(
    nrow(figure_audit) == 10L,
    all(figure_audit$Exists),
    all(figure_audit$Size_KB > 0),
    sum(figure_audit$Format == "png") == 5L,
    sum(figure_audit$Format == "pdf") == 5L
  )

  write.csv(
    figure_audit,
    file.path(
      output_dir,
      "figure_audit.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    pcoa_audit,
    file.path(
      output_dir,
      "pcoa_audit.csv"
    ),
    row.names = FALSE
  )

  for (key in names(plot_data)) {

    write.csv(
      plot_data[[key]],
      file.path(
        output_dir,
        paste0(
          key,
          "_plot_data.csv"
        )
      ),
      row.names = FALSE
    )
  }

  checksums <- tools::md5sum(
    input_files
  )

  write.csv(
    data.frame(
      File = names(checksums),
      MD5 = unname(checksums)
    ),
    file.path(
      output_dir,
      "visualization_input_checksums.csv"
    ),
    row.names = FALSE
  )

  writeLines(

    c(
      "Synthetic microbiome visualization",
      "Module version: 02",
      paste("Input directory:", input_dir),
      paste("PNG resolution:", dpi),
      "PCoA correction: Lingoes",
      "PCoA compartments: independently ordinated",
      "PCoA percentages: positive corrected eigenvalues",
      "Indicator filtering: significant_BH",
      "Negative adjusted fractions retained",
      "Variation fractions labelled to two decimal places",
      "Collected PCoA legends positioned below panels",
      "Indicator legends arranged vertically",
      "",
      capture.output(sessionInfo())
    ),

    file.path(
      output_dir,
      "visualization_provenance.txt"
    )
  )

  expected_audit_files <- c(
    "figure_audit.csv",
    "pcoa_audit.csv",
    "alpha_plot_data.csv",
    "pcoa_plot_data.csv",
    "permanova_plot_data.csv",
    "varpart_plot_data.csv",
    "indval_plot_data.csv",
    "visualization_input_checksums.csv",
    "visualization_provenance.txt"
  )

  audit_paths <- file.path(
    output_dir,
    expected_audit_files
  )

  stopifnot(
    all(file.exists(audit_paths)),
    all(file.info(audit_paths)$size > 0)
  )

  # ----------------------------------------------------------
  # 11. Final report
  # ----------------------------------------------------------

  print(
    figure_audit,
    row.names = FALSE
  )

  cat(
    "\nAlpha observations:",
    nrow(alpha_long)
  )

  cat(
    "\nPCoA samples:",
    nrow(plot_data$pcoa)
  )

  cat(
    "\nPERMANOVA effects:",
    nrow(permanova_data)
  )

  cat(
    "\nVariance fractions:",
    nrow(varpart_data)
  )

  cat(
    "\nSignificant family associations:",
    nrow(indicator_data)
  )

  cat(
    "\nFigures exported:",
    length(figure_files)
  )

  cat(
    "\nAudit and provenance files:",
    length(expected_audit_files)
  )

  cat(
    "\nVisualization validation: PASSED\n"
  )

  invisible(
    list(
      plots = plots,
      plot_data = plot_data,
      figure_audit = figure_audit,
      pcoa_audit = pcoa_audit
    )
  )
}
