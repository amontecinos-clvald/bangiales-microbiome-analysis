
# ============================================================
# Bangiales microbiome analysis
# Synthetic demonstration pipeline
# Version 1.0
#
# Purpose:
# Execute the complete statistical workflow using
# synthetic data without accessing confidential datasets.
# ============================================================

run_synthetic_analysis <- function(
    project_dir = ".",
    output_dir = "outputs/synthetic_demo",
    alpha_nperm = 999L,
    beta_nperm = 999L,
    indval_nperm = 999L,
    rarefaction_depth = 10000L,
    rarefaction_repeats = 20L
) {

  start_time <- Sys.time()

  # ----------------------------------------------------------
  # 01. Project configuration
  # ----------------------------------------------------------

  project_dir <- normalizePath(
    project_dir,
    winslash = "/",
    mustWork = TRUE
  )

  previous_wd <- getwd()

  on.exit(
    setwd(previous_wd),
    add = TRUE
  )

  setwd(project_dir)

  stopifnot(
    !file.exists(output_dir)
  )

  scripts <- c(
    "02_data_integration/build_synthetic_phyloseq.R",
    "03_statistical_analysis/alpha_diversity.R",
    "03_statistical_analysis/beta_diversity.R",
    "03_statistical_analysis/indicator_species_analysis.R"
  )

  missing_scripts <- scripts[
    !file.exists(scripts)
  ]

  if (length(missing_scripts) > 0L) {
    stop(
      "Missing scripts:\n",
      paste(missing_scripts, collapse = "\n")
    )
  }

  # ----------------------------------------------------------
  # 02. Dependency verification
  # ----------------------------------------------------------

  required_packages <- c(
    "phyloseq",
    "ape",
    "vegan",
    "picante",
    "permuco",
    "rstatix",
    "indicspecies",
    "permute"
  )

  missing_packages <- required_packages[
    !vapply(
      required_packages,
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

  # Load modules into an isolated environment

  modules <- new.env(
    parent = globalenv()
  )

  for (script in scripts) {
    sys.source(
      script,
      envir = modules
    )
  }

  required_functions <- c(
    "build_synthetic_phyloseq",
    "run_alpha",
    "run_q1",
    "run_indval"
  )

  stopifnot(
    all(
      vapply(
        required_functions,
        function(f) {
          exists(
            f,
            envir = modules,
            mode = "function",
            inherits = FALSE
          )
        },
        FUN.VALUE = logical(1)
      )
    )
  )

  dir.create(
    output_dir,
    recursive = TRUE
  )

  # ----------------------------------------------------------
  # 03. Synthetic data integration
  # ----------------------------------------------------------

  message(
    "\n[1/5] Integrating synthetic data"
  )

  integration <- modules$build_synthetic_phyloseq(
    input_dir = "data/synthetic",
    output_dir = file.path(
      output_dir,
      "01_integration"
    )
  )

  ps <- integration$phyloseq

  stopifnot(
    inherits(ps, "phyloseq"),
    phyloseq::nsamples(ps) == 128L,
    phyloseq::ntaxa(ps) == 200L
  )

  original_reads <- sum(
    phyloseq::sample_sums(ps)
  )

  # ----------------------------------------------------------
  # 04. Standardize metadata for statistical modules
  # ----------------------------------------------------------

  md <- as(
    phyloseq::sample_data(ps),
    "data.frame"
  )

  metadata_map <- c(
    Compartment = "niche",
    Host = "host",
    Site = "site",
    Season = "season",
    Replicate = "replicate"
  )

  stopifnot(
    all(
      names(metadata_map) %in% colnames(md)
    )
  )

  positions <- match(
    names(metadata_map),
    colnames(md)
  )

  colnames(md)[positions] <- unname(
    metadata_map
  )

  stopifnot(
    !anyDuplicated(colnames(md))
  )

  phyloseq::sample_data(ps) <-
    phyloseq::sample_data(md)

  stopifnot(
    all(
      c("niche", "host", "site", "season") %in%
        phyloseq::sample_variables(ps)
    ),
    phyloseq::nsamples(ps) == 128L,
    phyloseq::ntaxa(ps) == 200L,
    sum(phyloseq::sample_sums(ps)) ==
      original_reads
  )

  analysis_input <- file.path(
    output_dir,
    "01_integration",
    "synthetic_phyloseq_analysis_ready.rds"
  )

  saveRDS(
    ps,
    analysis_input
  )

  # ----------------------------------------------------------
  # 05. Alpha diversity
  # ----------------------------------------------------------

  message(
    "\n[2/5] Running alpha diversity"
  )

  alpha <- modules$run_alpha(
    input = analysis_input,
    output = file.path(
      output_dir,
      "02_alpha"
    ),
    include_root = TRUE,
    seed = 2026L,
    nperm = alpha_nperm,
    depth = rarefaction_depth,
    repeats = rarefaction_repeats
  )

  # ----------------------------------------------------------
  # 06. Beta diversity
  # ----------------------------------------------------------

  message(
    "\n[3/5] Running beta diversity"
  )

  beta <- modules$run_q1(
    input = analysis_input,
    output = file.path(
      output_dir,
      "03_beta"
    ),
    seed = 2026L,
    nperm = beta_nperm,
    strict_reference = FALSE,
    bray_input = "relative"
  )

  # ----------------------------------------------------------
  # 07. Indicator association analysis
  # ----------------------------------------------------------

  message(
    "\n[4/5] Running indicator associations"
  )

  indval <- modules$run_indval(
    input = analysis_input,
    output = file.path(
      output_dir,
      "04_indval"
    ),
    seed = 123L,
    nperm = indval_nperm,
    prevalence = 0,
    alpha = 0.05,
    max_order = 3L,
    family_mode = "aggregate"
  )

  # ----------------------------------------------------------
  # 08. Consolidated validation
  # ----------------------------------------------------------

  message(
    "\n[5/5] Validating pipeline outputs"
  )

  expected_outputs <- c(
    "01_integration/synthetic_phyloseq.rds",
    "01_integration/synthetic_integration_audit.csv",
    "01_integration/synthetic_phyloseq_analysis_ready.rds",
    "02_alpha/alpha_results.rds",
    "03_beta/q1_results.rds",
    "03_beta/beta_audit.csv",
    "04_indval/indval_results.rds",
    "04_indval/indval_audit.csv",
    "04_indval/family_aggregation_audit.csv",
    "04_indval/summary.csv"
  )

  output_exists <- file.exists(
    file.path(
      output_dir,
      expected_outputs
    )
  )

  output_audit <- data.frame(
    file = expected_outputs,
    exists = output_exists,
    status = ifelse(
      output_exists,
      "PASSED",
      "FAILED"
    )
  )

  utils::write.csv(
    output_audit,
    file.path(
      output_dir,
      "pipeline_output_audit.csv"
    ),
    row.names = FALSE
  )

  stopifnot(
    all(output_exists),
    nrow(indval$summary) == 4L,
    all(indval$audit$integrity_checks == "PASSED"),
    indval$aggregation_audit$
      maximum_abundance_discrepancy == 0
  )

  # ----------------------------------------------------------
  # 09. Execution summary
  # ----------------------------------------------------------

  end_time <- Sys.time()

  elapsed_seconds <- as.numeric(
    difftime(
      end_time,
      start_time,
      units = "secs"
    )
  )

  pipeline_summary <- data.frame(
    module = c(
      "Synthetic data integration",
      "Metadata standardization",
      "Alpha diversity",
      "Beta diversity",
      "Indicator associations",
      "Output validation"
    ),
    status = rep("PASSED", 6L)
  )

  utils::write.csv(
    pipeline_summary,
    file.path(
      output_dir,
      "pipeline_summary.csv"
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # 10. Reproducible provenance
  # ----------------------------------------------------------

  package_versions <- vapply(
    required_packages,
    function(pkg) {
      as.character(
        utils::packageVersion(pkg)
      )
    },
    FUN.VALUE = character(1)
  )

  utils::write.csv(
    data.frame(
      package = names(package_versions),
      version = unname(package_versions)
    ),
    file.path(
      output_dir,
      "package_versions.csv"
    ),
    row.names = FALSE
  )

  script_checksums <- tools::md5sum(
    scripts
  )

  utils::write.csv(
    data.frame(
      script = names(script_checksums),
      MD5 = unname(script_checksums)
    ),
    file.path(
      output_dir,
      "script_checksums.csv"
    ),
    row.names = FALSE
  )

  provenance <- c(
    "Bangiales microbiome synthetic demonstration",
    "Pipeline version: 1.0",
    "Dataset: synthetic",
    paste("Samples:", phyloseq::nsamples(ps)),
    paste("ASVs:", phyloseq::ntaxa(ps)),
    paste("Total reads:", original_reads),
    paste("Alpha permutations:", alpha_nperm),
    paste("Beta permutations:", beta_nperm),
    paste("IndVal permutations:", indval_nperm),
    paste("Rarefaction depth:", rarefaction_depth),
    paste("Rarefaction repeats:", rarefaction_repeats),
    "Alpha seed: 2026",
    "Beta seed: 2026",
    "IndVal seed: 123",
    "Bray-Curtis input: relative abundance",
    "ASV maximum association order: 3",
    "Family mode: aggregate",
    "Synthetic demonstration settings.",
    "Results do not represent biological findings.",
    paste("Started:", start_time),
    paste("Finished:", end_time),
    paste("Elapsed seconds:", elapsed_seconds),
    "",
    capture.output(sessionInfo())
  )

  writeLines(
    provenance,
    file.path(
      output_dir,
      "pipeline_provenance.txt"
    )
  )

  # ----------------------------------------------------------
  # 11. Final report
  # ----------------------------------------------------------

  cat("\n========================================\n")
  cat("SYNTHETIC PIPELINE EXECUTION SUMMARY\n")
  cat("========================================\n")

  print(
    pipeline_summary,
    row.names = FALSE
  )

  cat("\nSamples:", phyloseq::nsamples(ps))
  cat("\nASVs:", phyloseq::ntaxa(ps))
  cat("\nTotal reads:", original_reads)
  cat("\nElapsed seconds:", elapsed_seconds)
  cat("\nOutput directory:", output_dir)
  cat("\n\nSynthetic pipeline validation: PASSED\n")

  invisible(
    list(
      integration = integration,
      alpha = alpha,
      beta = beta,
      indval = indval,
      summary = pipeline_summary,
      output_audit = output_audit,
      elapsed_seconds = elapsed_seconds
    )
  )
}
