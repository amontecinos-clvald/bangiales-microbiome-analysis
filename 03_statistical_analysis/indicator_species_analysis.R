
# ============================================================
# Indicator association analysis: Bangiales microbiome
# Version 0.3
#
# Features:
# - ASV-level indicator association analysis
# - Configurable maximum association order
# - Independent family-level aggregation
# - Archived family matrix compatibility
# - Benjamini-Hochberg correction
# - Computational integrity checks
# - Historical reference comparison
# - Reproducible provenance and audit outputs
# ============================================================

run_indval <- function(
    input,
    output,
    family_workspace = NULL,
    seed = 123L,
    nperm = 9999L,
    prevalence = 0,
    alpha = 0.05,
    reference = NULL,
    max_order = NULL,
    family_mode = NULL
) {

  # ----------------------------------------------------------
  # 01. Dependencies and configuration
  # ----------------------------------------------------------

  required_packages <- c(
    "phyloseq",
    "indicspecies",
    "permute"
  )

  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Missing package: ", pkg)
    }
  }

  stopifnot(
    file.exists(input),
    !file.exists(output),
    length(prevalence) == 1L,
    prevalence >= 0,
    prevalence <= 1,
    length(alpha) == 1L,
    alpha > 0,
    alpha < 1,
    length(nperm) == 1L,
    nperm >= 1,
    nperm == as.integer(nperm),
    length(seed) == 1L,
    is.finite(seed),
    seed == as.integer(seed)
  )

  if (!is.null(max_order)) {
    stopifnot(
      length(max_order) == 1L,
      max_order == as.integer(max_order),
      max_order >= 1L,
      max_order <= 4L
    )
  }

  # Preserve historical behavior when family_mode is omitted

  if (is.null(family_mode)) {
    family_mode <- if (is.null(family_workspace)) {
      "none"
    } else {
      "archived"
    }
  }

  family_mode <- match.arg(
    family_mode,
    c("none", "aggregate", "archived")
  )

  if (family_mode == "archived") {
    stopifnot(
      !is.null(family_workspace),
      file.exists(family_workspace)
    )
  }

  if (family_mode != "archived" &&
      !is.null(family_workspace)) {
    stop(
      "family_workspace is only used in archived mode."
    )
  }

  if (!is.null(reference)) {
    stopifnot(file.exists(reference))
  }

  compartments <- c(
    "Endophytic",
    "Epiphytic"
  )

  ps <- readRDS(input)

  stopifnot(inherits(ps, "phyloseq"))

  # ----------------------------------------------------------
  # 02. Extract and validate abundance matrices
  # ----------------------------------------------------------

  matrix_data <- function(p) {

    stopifnot(inherits(p, "phyloseq"))

    x <- as(
      phyloseq::otu_table(p),
      "matrix"
    )

    if (phyloseq::taxa_are_rows(p)) {
      x <- t(x)
    }

    md <- data.frame(
      as(
        phyloseq::sample_data(p),
        "data.frame"
      )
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
      "host" %in% names(md)
    )

    md <- md[
      rownames(x), , drop = FALSE
    ]

    stopifnot(
      !anyNA(md$host),
      identical(
        rownames(x),
        rownames(md)
      )
    )

    list(
      x = x,
      md = md
    )
  }

  d <- matrix_data(ps)

  stopifnot(
    "niche" %in% names(d$md),
    !anyNA(d$md$niche),
    setequal(
      unique(as.character(d$md$niche)),
      compartments
    )
  )

  for (n in compartments) {

    keep <- d$md$niche == n

    stopifnot(
      length(unique(d$md$host[keep])) == 4L
    )
  }

  # ----------------------------------------------------------
  # 03. Relative abundance normalization
  # ----------------------------------------------------------

  normalize_relative <- function(x) {

    stopifnot(
      all(is.finite(x)),
      all(x >= 0),
      all(rowSums(x) > 0)
    )

    x <- sweep(
      x,
      1,
      rowSums(x),
      "/"
    )

    stopifnot(
      all(abs(rowSums(x) - 1) < 1e-10)
    )

    x
  }

  # ----------------------------------------------------------
  # 04. Indicator association fitting
  # ----------------------------------------------------------

  fit_one <- function(
      x,
      host,
      single,
      label,
      order_limit = NULL
  ) {

    stopifnot(
      nlevels(host) == 4L,
      ncol(x) > 0,
      length(host) == nrow(x),
      !anyNA(host),
      all(is.finite(x)),
      all(x >= 0),
      all(colSums(x) > 0)
    )

    message(
      "Running ", label,
      " (", ncol(x), " features)"
    )

    set.seed(seed)

    fit_args <- list(
      x = x,
      cluster = host,
      func = "IndVal.g",
      duleg = single,
      control = permute::how(
        nperm = nperm
      )
    )

    if (!is.null(order_limit) && !single) {
      fit_args$max.order <- order_limit
    }

    fit <- do.call(
      indicspecies::multipatt,
      fit_args
    )

    tab <- fit$sign

    stopifnot(
      setequal(
        rownames(tab),
        colnames(x)
      ),
      !anyDuplicated(rownames(tab)),
      all(is.finite(tab$stat)),
      all(tab$stat >= 0),
      all(tab$stat <= 1 + 1e-10),
      all(
        tab$p.value >= 0 &
          tab$p.value <= 1,
        na.rm = TRUE
      )
    )

    group_columns <- paste0(
      "s.",
      levels(host)
    )

    stopifnot(
      all(group_columns %in% names(tab))
    )

    association_order <- rowSums(
      tab[, group_columns, drop = FALSE]
    )

    if (single) {
      stopifnot(
        all(association_order == 1L)
      )
    }

    if (!is.null(order_limit) && !single) {
      stopifnot(
        all(association_order <= order_limit)
      )
    }

    # Missing p-values are expected only when
    # all host groups form the selected association.

    stopifnot(
      all(
        is.na(tab$p.value) ==
          (association_order == nlevels(host))
      )
    )

    tab$feature <- rownames(tab)

    tab$p_BH <- stats::p.adjust(
      tab$p.value,
      method = "BH"
    )

    tab$significant_BH <-
      !is.na(tab$p_BH) &
      tab$p_BH < alpha

    tab$significant_raw <-
      !is.na(tab$p.value) &
      tab$p.value < alpha

    stopifnot(
      isTRUE(
        all.equal(
          tab$p_BH,
          stats::p.adjust(
            tab$p.value,
            method = "BH"
          )
        )
      ),
      sum(tab$significant_BH) <=
        sum(tab$significant_raw)
    )

    summary <- data.frame(
      analysis = label,
      samples = nrow(x),
      features = ncol(x),
      valid_p = sum(!is.na(tab$p.value)),
      raw_significant = sum(
        tab$significant_raw
      ),
      BH_significant = sum(
        tab$significant_BH
      )
    )

    audit <- data.frame(
      analysis = label,
      samples = nrow(x),
      features = ncol(x),
      host_groups = nlevels(host),
      missing_p = sum(is.na(tab$p.value)),
      minimum_order = min(association_order),
      maximum_order = max(association_order),
      single_group_only = single,
      permutations = nperm,
      seed = seed,
      integrity_checks = "PASSED"
    )

    list(
      fit = fit,
      table = tab,
      summary = summary,
      audit = audit
    )
  }

  # ----------------------------------------------------------
  # 05. ASV-level analysis
  # ----------------------------------------------------------

  results <- list()

  for (n in compartments) {

    keep <- d$md$niche == n

    x <- d$x[
      keep, , drop = FALSE
    ]

    x <- normalize_relative(x)

    x <- x[
      ,
      colSums(x) > 0 &
        colMeans(x > 0) >= prevalence,
      drop = FALSE
    ]

    host <- factor(
      as.character(d$md$host[keep])
    )

    label <- paste0("ASV_", n)

    results[[label]] <- fit_one(
      x = x,
      host = host,
      single = FALSE,
      label = label,
      order_limit = max_order
    )
  }

  # ----------------------------------------------------------
  # 06. Independent family aggregation
  # ----------------------------------------------------------

  aggregation_audit <- NULL

  if (family_mode == "aggregate") {

    taxonomy <- as(
      phyloseq::tax_table(ps),
      "matrix"
    )

    stopifnot(
      "Family" %in% colnames(taxonomy),
      !anyNA(taxonomy[, "Family"]),
      all(
        nzchar(
          trimws(taxonomy[, "Family"])
        )
      )
    )

    # Aggregate raw abundances before normalization

    ps_family <- phyloseq::tax_glom(
      ps,
      taxrank = "Family",
      NArm = FALSE
    )

    original_reads <- phyloseq::sample_sums(ps)

    family_reads <- phyloseq::sample_sums(
      ps_family
    )

    stopifnot(
      setequal(
        names(original_reads),
        names(family_reads)
      )
    )

    family_reads <- family_reads[
      names(original_reads)
    ]

    max_difference <- max(
      abs(original_reads - family_reads)
    )

    tolerance <- 1e-10 * max(
      1,
      max(original_reads)
    )

    stopifnot(
      phyloseq::nsamples(ps_family) ==
        phyloseq::nsamples(ps),
      max_difference <= tolerance,
      isTRUE(
        all.equal(
          sum(original_reads),
          sum(family_reads),
          tolerance = 1e-10
        )
      )
    )

    f <- matrix_data(ps_family)

    taxonomy_family <- as(
      phyloseq::tax_table(ps_family),
      "matrix"
    )

    family_names <- taxonomy_family[
      colnames(f$x),
      "Family"
    ]

    # Reject ambiguous family labels rather than
    # silently merging unrelated taxonomic lineages.

    stopifnot(
      !anyNA(family_names),
      !anyDuplicated(family_names),
      all(nzchar(trimws(family_names))),
      setequal(
        rownames(f$x),
        rownames(d$x)
      )
    )

    colnames(f$x) <- family_names

    aggregation_audit <- data.frame(
      original_ASVs = phyloseq::ntaxa(ps),
      aggregated_families = phyloseq::ntaxa(
        ps_family
      ),
      original_samples = phyloseq::nsamples(ps),
      aggregated_samples = phyloseq::nsamples(
        ps_family
      ),
      original_reads = sum(original_reads),
      aggregated_reads = sum(family_reads),
      maximum_abundance_discrepancy =
        max_difference,
      integrity_checks = "PASSED"
    )

    for (n in compartments) {

      keep <- f$md$niche == n

      x <- f$x[
        keep, , drop = FALSE
      ]

      x <- normalize_relative(x)

      x <- x[
        , colSums(x) > 0,
        drop = FALSE
      ]

      host <- factor(
        as.character(f$md$host[keep])
      )

      label <- paste0("Family_", n)

      results[[label]] <- fit_one(
        x = x,
        host = host,
        single = TRUE,
        label = label
      )
    }
  }

  # ----------------------------------------------------------
  # 07. Archived family matrix compatibility
  # ----------------------------------------------------------

  if (family_mode == "archived") {

    e <- new.env(
      parent = emptyenv()
    )

    load(
      family_workspace,
      envir = e
    )

    for (n in compartments) {

      key <- if (n == "Endophytic") {
        "ps_endo_family_rel"
      } else {
        "ps_epi_family_rel"
      }

      if (!exists(
        key,
        envir = e,
        inherits = FALSE
      )) {
        stop(
          "Missing archived object: ",
          key
        )
      }

      f <- matrix_data(
        get(
          key,
          envir = e,
          inherits = FALSE
        )
      )

      stopifnot(
        setequal(
          rownames(f$x),
          rownames(d$x)[d$md$niche == n]
        ),
        all(
          as.character(f$md$host) ==
            as.character(
              d$md[rownames(f$x), "host"]
            )
        )
      )

      # Preserve historical abundance matrix and
      # factor ordering without renormalization.

      x <- f$x[
        , colSums(f$x) > 0,
        drop = FALSE
      ]

      label <- paste0("Family_", n)

      results[[label]] <- fit_one(
        x = x,
        host = factor(f$md$host),
        single = TRUE,
        label = label
      )
    }
  }

  # ----------------------------------------------------------
  # 08. Historical ASV reference comparison
  # ----------------------------------------------------------

  comparison <- NULL

  if (!is.null(reference)) {

    old <- readRDS(reference)

    comparison <- do.call(
      rbind,
      lapply(
        compartments,
        function(n) {

          a <- results[[
            paste0("ASV_", n)
          ]]$fit$sign

          key <- if (n == "Endophytic") {
            "endo"
          } else {
            "epi"
          }

          b <- old[[key]]$sign

          same <- setequal(
            rownames(a),
            rownames(b)
          )

          if (!same) {

            return(
              data.frame(
                niche = n,
                same_features = FALSE,
                max_stat_diff = NA_real_,
                same_index = NA,
                same_p = NA
              )
            )
          }

          b <- b[
            rownames(a), ,
            drop = FALSE
          ]

          data.frame(
            niche = n,
            same_features = TRUE,
            max_stat_diff = max(
              abs(a$stat - b$stat),
              na.rm = TRUE
            ),
            same_index = isTRUE(
              all.equal(a$index, b$index)
            ),
            same_p = isTRUE(
              all.equal(
                a$p.value,
                b$p.value
              )
            )
          )
        }
      )
    )
  }

  # ----------------------------------------------------------
  # 09. Consolidated summaries and integrity checks
  # ----------------------------------------------------------

  summary <- do.call(
    rbind,
    lapply(
      results,
      function(z) z$summary
    )
  )

  audit <- do.call(
    rbind,
    lapply(
      results,
      function(z) z$audit
    )
  )

  expected_analyses <- if (
    family_mode == "none"
  ) {
    2L
  } else {
    4L
  }

  stopifnot(
    length(results) == expected_analyses,
    nrow(summary) == expected_analyses,
    nrow(audit) == expected_analyses,
    all(
      audit$integrity_checks == "PASSED"
    )
  )

  # ----------------------------------------------------------
  # 10. Export results
  # ----------------------------------------------------------

  dir.create(
    output,
    recursive = TRUE
  )

  for (k in names(results)) {

    utils::write.csv(
      results[[k]]$table,
      file.path(
        output,
        paste0(k, ".csv")
      ),
      row.names = FALSE
    )
  }

  utils::write.csv(
    summary,
    file.path(output, "summary.csv"),
    row.names = FALSE
  )

  utils::write.csv(
    audit,
    file.path(output, "indval_audit.csv"),
    row.names = FALSE
  )

  if (!is.null(aggregation_audit)) {

    utils::write.csv(
      aggregation_audit,
      file.path(
        output,
        "family_aggregation_audit.csv"
      ),
      row.names = FALSE
    )
  }

  if (!is.null(comparison)) {

    utils::write.csv(
      comparison,
      file.path(
        output,
        "reference_comparison.csv"
      ),
      row.names = FALSE
    )
  }

  saveRDS(
    results,
    file.path(
      output,
      "indval_results.rds"
    )
  )

  # ----------------------------------------------------------
  # 11. Reproducible provenance
  # ----------------------------------------------------------

  provenance <- c(
    "Indicator association analysis",
    "Module version: 0.3",
    paste(
      "Input MD5:",
      tools::md5sum(input)
    ),
    paste("Seed per fit:", seed),
    paste("Permutations:", nperm),
    paste("ASV prevalence:", prevalence),
    paste("Alpha:", alpha),
    paste("Family mode:", family_mode),
    paste(
      "ASV maximum association order:",
      if (is.null(max_order)) {
        "Package default"
      } else {
        max_order
      }
    ),
    "Family associations restricted to single hosts.",
    "BH applied separately to each analysis.",
    "Missing p-values excluded from BH correction.",
    "Free permutations; associations are not adjusted for site or season.",
    "Seed reset before every fit.",
    "ASV prevalence filtering applied after normalization.",
    "Family aggregation does not apply ASV prevalence filtering.",
    "Historical family permutation equivalence not verified."
  )

  if (family_mode == "archived") {

    provenance <- c(
      provenance,
      paste(
        "Family workspace MD5:",
        tools::md5sum(family_workspace)
      )
    )
  }

  if (!is.null(reference)) {

    provenance <- c(
      provenance,
      paste(
        "Reference MD5:",
        tools::md5sum(reference)
      )
    )
  }

  provenance <- c(
    provenance,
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

  # ----------------------------------------------------------
  # 12. Final report
  # ----------------------------------------------------------

  print(summary)

  print(audit)

  if (!is.null(aggregation_audit)) {
    print(aggregation_audit)
  }

  if (!is.null(comparison)) {
    print(comparison)
  }

  cat(
    "\nIndicator analysis validation: PASSED\n"
  )

  invisible(
    list(
      results = results,
      summary = summary,
      comparison = comparison,
      audit = audit,
      aggregation_audit = aggregation_audit
    )
  )
}

