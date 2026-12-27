
# ============================================================
# Bangiales microbiome analysis
# Beta diversity analysis module
#
# Methods:
# - Bray-Curtis dissimilarity
# - Marginal PERMANOVA
# - PERMDISP
# - Hellinger-based variation partitioning
# - Computational integrity checks
# - Reproducible provenance
# ============================================================

run_q1 <- function(
    input,
    output,
    seed = 2026L,
    nperm = 999L,
    strict_reference = TRUE,
    bray_input = c("raw", "relative")
) {

  # ----------------------------------------------------------
  # 01. Dependencies and configuration
  # ----------------------------------------------------------

  required_packages <- c(
    "phyloseq",
    "vegan",
    "permute"
  )

  for (pkg in required_packages) {

    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Missing package: ", pkg)
    }
  }

  bray_input <- match.arg(bray_input)

  stopifnot(
    file.exists(input),
    !file.exists(output),
    length(seed) == 1L,
    is.finite(seed),
    seed == as.integer(seed),
    length(nperm) == 1L,
    nperm >= 1L,
    nperm == as.integer(nperm),
    is.logical(strict_reference),
    length(strict_reference) == 1L,
    !is.na(strict_reference)
  )

  ps <- readRDS(input)

  stopifnot(
    inherits(ps, "phyloseq")
  )

  # ----------------------------------------------------------
  # 02. Extract abundance matrix and metadata
  # ----------------------------------------------------------

  x <- as(
    phyloseq::otu_table(ps),
    "matrix"
  )

  if (phyloseq::taxa_are_rows(ps)) {
    x <- t(x)
  }

  md <- data.frame(
    as(
      phyloseq::sample_data(ps),
      "data.frame"
    )
  )

  required_variables <- c(
    "niche",
    "host",
    "site",
    "season"
  )

  stopifnot(
    is.numeric(x),
    !is.null(rownames(x)),
    !is.null(colnames(x)),
    !anyDuplicated(rownames(x)),
    !anyDuplicated(colnames(x)),
    !anyDuplicated(rownames(md)),
    setequal(rownames(x), rownames(md)),
    all(is.finite(x)),
    all(x >= 0),
    all(rowSums(x) > 0),
    all(required_variables %in% names(md))
  )

  md <- md[
    rownames(x), , drop = FALSE
  ]

  stopifnot(
    identical(rownames(x), rownames(md)),
    !anyNA(md[, required_variables])
  )

  compartments <- c(
    "Endophytic",
    "Epiphytic"
  )

  stopifnot(
    setequal(
      unique(as.character(md$niche)),
      compartments
    )
  )

  # ----------------------------------------------------------
  # 03. Optional historical reference checks
  # ----------------------------------------------------------

  if (strict_reference) {

    stopifnot(
      phyloseq::nsamples(ps) == 124L,
      phyloseq::ntaxa(ps) == 2502L,
      sum(x) == 6384200,
      sum(md$niche == "Endophytic") == 62L,
      sum(md$niche == "Epiphytic") == 62L,
      !any(
        c("E-12", "E-42", "F-12", "F-42") %in%
          rownames(x)
      )
    )

    message(
      "Historical reference integrity: PASSED"
    )
  }

  # ----------------------------------------------------------
  # 04. Compartment-specific analysis
  # ----------------------------------------------------------

  fit_compartment <- function(compartment) {

    message(
      "\nRunning beta diversity: ",
      compartment
    )

    keep <- md$niche == compartment

    m <- x[
      keep, , drop = FALSE
    ]

    metadata <- md[
      keep, , drop = FALSE
    ]

    metadata$host <- factor(
      metadata$host
    )

    metadata$site <- factor(
      metadata$site
    )

    metadata$season <- factor(
      metadata$season
    )

    metadata <- droplevels(metadata)

    stopifnot(
      identical(
        rownames(m),
        rownames(metadata)
      ),
      nlevels(metadata$host) == 4L,
      nlevels(metadata$site) == 2L,
      nlevels(metadata$season) == 2L,
      all(rowSums(m) > 0)
    )

    # Validate additive model estimability

    design <- stats::model.matrix(
      ~ host + site + season,
      data = metadata
    )

    model_rank <- qr(design)$rank

    stopifnot(
      model_rank == ncol(design),
      model_rank == 6L,
      nrow(design) > model_rank
    )

    # --------------------------------------------------------
    # 05. Bray-Curtis dissimilarity
    # --------------------------------------------------------

    m_bray <- if (bray_input == "relative") {

      vegan::decostand(
        m,
        method = "total"
      )

    } else {

      m
    }

    if (bray_input == "relative") {

      stopifnot(
        all(
          abs(rowSums(m_bray) - 1) < 1e-10
        )
      )
    }

    bray <- vegan::vegdist(
      m_bray,
      method = "bray"
    )

    expected_pairs <- choose(
      nrow(m),
      2L
    )

    stopifnot(
      inherits(bray, "dist"),
      length(bray) == expected_pairs,
      all(is.finite(bray)),
      all(bray >= 0),
      all(bray <= 1 + 1e-10),
      identical(
        attr(bray, "Labels"),
        rownames(metadata)
      )
    )

    # --------------------------------------------------------
    # 06. Marginal PERMANOVA
    # --------------------------------------------------------

    set.seed(seed)

    permanova <- vegan::adonis2(
      bray ~ host + site + season,
      data = metadata,
      permutations = permute::how(
        nperm = nperm
      ),
      by = "margin"
    )

    permanova_table <- as.data.frame(
      permanova
    )

    stopifnot(
      all(
        c("host", "site", "season") %in%
          rownames(permanova_table)
      )
    )

    # --------------------------------------------------------
    # 07. PERMDISP
    # --------------------------------------------------------

    factors <- c(
      "host",
      "site",
      "season"
    )

    dispersion_models <- list()

    dispersion_tests <- list()

    dispersion_rows <- lapply(
      factors,
      function(variable) {

        group <- metadata[[variable]]

        dispersion <- vegan::betadisper(
          bray,
          group = group,
          type = "median"
        )

        set.seed(seed)

        test <- vegan::permutest(
          dispersion,
          permutations = permute::how(
            nperm = nperm
          )
        )

        dispersion_models[[variable]] <<-
          dispersion

        dispersion_tests[[variable]] <<-
          test

        tab <- as.data.frame(
          test$tab
        )

        data.frame(
          Factor = variable,
          Df = tab[1, "Df"],
          F = tab[1, "F"],
          p_value = tab[1, "Pr(>F)"],
          stringsAsFactors = FALSE
        )
      }
    )

    permdisp <- do.call(
      rbind,
      dispersion_rows
    )

    stopifnot(
      nrow(permdisp) == 3L,
      all(is.finite(permdisp$F)),
      all(is.finite(permdisp$p_value)),
      all(permdisp$p_value >= 0),
      all(permdisp$p_value <= 1)
    )

    # --------------------------------------------------------
    # 08. Hellinger transformation
    # --------------------------------------------------------

    hellinger <- vegan::decostand(
      m,
      method = "hellinger"
    )

    stopifnot(
      all(is.finite(hellinger)),
      all(hellinger >= 0),
      all(
        abs(
          rowSums(hellinger^2) - 1
        ) < 1e-10
      )
    )

    # --------------------------------------------------------
    # 09. Variation partitioning
    # --------------------------------------------------------

    vp <- vegan::varpart(
      hellinger,
      ~ host,
      ~ site + season,
      data = metadata
    )

    fractions <- vp$part$indfract

    # Support alternative vegan column names
r2_candidates <- c(
  "Adj.R.squared",
  "Adj.R.square"
)

r2_column <- intersect(
  r2_candidates,
  colnames(fractions)
)

if (length(r2_column) != 1L) {
  stop(
    "Unexpected varpart output. Available columns: ",
    paste(colnames(fractions), collapse = ", ")
  )
}

adjusted_r2 <- fractions[[r2_column]]

    stopifnot(
      length(adjusted_r2) == 4L,
      all(is.finite(adjusted_r2)),
      abs(sum(adjusted_r2) - 1) < 1e-8
    )

    varpart_table <- data.frame(
      Fraction = c(
        "Pure_host",
        "Pure_environment",
        "Shared",
        "Residual"
      ),
      Adjusted_R2 = adjusted_r2,
      Percentage = 100 * adjusted_r2,
      row.names = NULL
    )

    # Negative adjusted fractions are retained.
    # They are not truncated to zero.

    # --------------------------------------------------------
    # 10. Computational audit
    # --------------------------------------------------------

    audit <- data.frame(
      compartment = compartment,
      samples = nrow(m),
      ASVs = ncol(m),
      total_reads = sum(m),
      host_levels = nlevels(metadata$host),
      site_levels = nlevels(metadata$site),
      season_levels = nlevels(metadata$season),
      model_rank = model_rank,
      observed_distances = length(bray),
      expected_distances = expected_pairs,
      minimum_distance = min(bray),
      maximum_distance = max(bray),
      varpart_fraction_sum = sum(adjusted_r2),
      bray_input = bray_input,
      permutations = nperm,
      seed = seed,
      integrity_checks = "PASSED"
    )

    print(permanova)

    print(permdisp)

    print(varpart_table)

    print(audit)

    invisible(
      list(
        compartment = compartment,
        sample_ids = rownames(m),
        metadata = metadata,
        bray = bray,
        permanova = permanova,
        permdisp = permdisp,
        dispersion_models = dispersion_models,
        dispersion_tests = dispersion_tests,
        varpart = vp,
        varpart_table = varpart_table,
        audit = audit
      )
    )
  }

  # ----------------------------------------------------------
  # 11. Execute both compartments
  # ----------------------------------------------------------

  results <- list()

  for (compartment in compartments) {

    results[[compartment]] <- fit_compartment(
      compartment
    )
  }

  audit <- do.call(
    rbind,
    lapply(
      results,
      function(z) z$audit
    )
  )

  stopifnot(
    length(results) == 2L,
    nrow(audit) == 2L,
    all(audit$integrity_checks == "PASSED"),
    sum(audit$samples) == nrow(x),
    sum(audit$total_reads) == sum(x)
  )

  # ----------------------------------------------------------
  # 12. Export results
  # ----------------------------------------------------------

  dir.create(
    output,
    recursive = TRUE
  )

  for (compartment in compartments) {

    z <- results[[compartment]]

    utils::write.csv(
      as.data.frame(z$permanova),
      file.path(
        output,
        paste0(
          compartment,
          "_PERMANOVA.csv"
        )
      ),
      row.names = TRUE
    )

    utils::write.csv(
      z$permdisp,
      file.path(
        output,
        paste0(
          compartment,
          "_PERMDISP.csv"
        )
      ),
      row.names = FALSE
    )

    utils::write.csv(
      z$varpart_table,
      file.path(
        output,
        paste0(
          compartment,
          "_varpart.csv"
        )
      ),
      row.names = FALSE
    )
  }

  utils::write.csv(
    audit,
    file.path(
      output,
      "beta_audit.csv"
    ),
    row.names = FALSE
  )

  saveRDS(
    results,
    file.path(
      output,
      "q1_results.rds"
    )
  )

  # ----------------------------------------------------------
  # 13. Reproducible provenance
  # ----------------------------------------------------------

  provenance <- c(
    "Bangiales microbiome beta diversity analysis",
    paste(
      "Input MD5:",
      tools::md5sum(input)
    ),
    paste("Samples:", nrow(x)),
    paste("ASVs:", ncol(x)),
    paste("Total reads:", sum(x)),
    paste("Seed:", seed),
    paste("Permutations:", nperm),
    paste("Strict reference:", strict_reference),
    paste("Bray input:", bray_input),
    "Distance: Bray-Curtis.",
    "PERMANOVA: marginal effects.",
    "Model: host + site + season.",
    "Permutation design: free permutations.",
    "PERMDISP: spatial median.",
    "Variation partitioning: Hellinger transformation.",
    "Explanatory sets: host versus site + season.",
    "Variation fractions: adjusted R-squared.",
    "Negative adjusted fractions retained.",
    "",
    "Session information:",
    capture.output(sessionInfo())
  )

  writeLines(
    provenance,
    file.path(
      output,
      "provenance.txt"
    )
  )

  expected_files <- c(
    "Endophytic_PERMANOVA.csv",
    "Endophytic_PERMDISP.csv",
    "Endophytic_varpart.csv",
    "Epiphytic_PERMANOVA.csv",
    "Epiphytic_PERMDISP.csv",
    "Epiphytic_varpart.csv",
    "beta_audit.csv",
    "q1_results.rds",
    "provenance.txt"
  )

  stopifnot(
    all(
      file.exists(
        file.path(output, expected_files)
      )
    )
  )

  cat(
    "\nBeta diversity validation: PASSED\n"
  )

  invisible(results)
}

# ============================================================
# Optional command-line execution
# ============================================================

if (!interactive() && sys.nframe() == 0L) {

  args <- commandArgs(
    trailingOnly = TRUE
  )

  if (length(args) != 2L) {

    stop(
      paste(
        "Usage:",
        "Rscript beta_diversity.R",
        "input.rds new_output_directory"
      )
    )
  }

  run_q1(
    input = args[1],
    output = args[2]
  )
}
