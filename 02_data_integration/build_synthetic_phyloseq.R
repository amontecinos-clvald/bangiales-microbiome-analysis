
# ============================================================
# Synthetic microbiome data integration
# Bangiales Microbiome Analysis
# Author: Alejandro Montecinos, PhD
#
# Purpose:
# Integrate synthetic abundance, metadata, taxonomy and
# phylogenetic information into a validated phyloseq object.
#
# No confidential research data are required.
# ============================================================

build_synthetic_phyloseq <- function(
    input_dir = "data/synthetic",
    output_dir = "outputs/synthetic"
) {

  # ----------------------------------------------------------
  # 1. Dependency checks
  # ----------------------------------------------------------

  required_packages <- c("phyloseq", "ape")

  missing_packages <- required_packages[
    !vapply(
      required_packages,
      requireNamespace,
      quietly = TRUE,
      FUN.VALUE = logical(1)
    )
  ]

  if (length(missing_packages) > 0) {
    stop(
      "Missing packages: ",
      paste(missing_packages, collapse = ", ")
    )
  }

  # ----------------------------------------------------------
  # 2. Input file validation
  # ----------------------------------------------------------

  files <- file.path(
    input_dir,
    c(
      "synthetic_asv_table.csv",
      "synthetic_metadata.csv",
      "synthetic_taxonomy.csv",
      "synthetic_tree.nwk"
    )
  )

  if (!all(file.exists(files))) {
    stop(
      "Missing input files: ",
      paste(
        files[!file.exists(files)],
        collapse = ", "
      )
    )
  }

  # ----------------------------------------------------------
  # 3. Import abundance matrix
  # ----------------------------------------------------------

  abundance <- read.csv(
    files[1],
    row.names = 1,
    check.names = FALSE
  )

  abundance <- as.matrix(abundance)

  stopifnot(
    is.numeric(abundance),
    all(is.finite(abundance)),
    all(abundance >= 0),
    all(abundance == floor(abundance)),
    !anyDuplicated(rownames(abundance)),
    !anyDuplicated(colnames(abundance))
  )

  # ----------------------------------------------------------
  # 4. Import metadata
  # ----------------------------------------------------------

  metadata <- read.csv(
    files[2],
    row.names = 1,
    stringsAsFactors = FALSE
  )

  required_variables <- c(
    "Compartment",
    "Host",
    "Site",
    "Season",
    "Replicate"
  )

  stopifnot(
    all(required_variables %in% colnames(metadata)),
    !anyDuplicated(rownames(metadata)),
    !anyNA(metadata[, required_variables]),
    setequal(
      colnames(abundance),
      rownames(metadata)
    )
  )

  metadata <- metadata[
    colnames(abundance),
    ,
    drop = FALSE
  ]

  factor_variables <- c(
    "Compartment",
    "Host",
    "Site",
    "Season"
  )

  metadata[factor_variables] <- lapply(
    metadata[factor_variables],
    factor
  )

  # ----------------------------------------------------------
  # 5. Import taxonomy
  # ----------------------------------------------------------

  taxonomy <- read.csv(
    files[3],
    row.names = 1,
    stringsAsFactors = FALSE
  )

  taxonomy <- as.matrix(taxonomy)

  stopifnot(
    !anyDuplicated(rownames(taxonomy)),
    setequal(
      rownames(abundance),
      rownames(taxonomy)
    )
  )

  taxonomy <- taxonomy[
    rownames(abundance),
    ,
    drop = FALSE
  ]

  # ----------------------------------------------------------
  # 6. Import phylogenetic tree
  # ----------------------------------------------------------

  tree <- ape::read.tree(files[4])

  stopifnot(
    inherits(tree, "phylo"),
    !anyDuplicated(tree$tip.label),
    setequal(
      rownames(abundance),
      tree$tip.label
    ),
    ape::is.rooted(tree),
    all(is.finite(tree$edge.length)),
    all(tree$edge.length > 0)
  )

  # ----------------------------------------------------------
  # 7. Construct phyloseq object
  # ----------------------------------------------------------

  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(
      abundance,
      taxa_are_rows = TRUE
    ),
    phyloseq::sample_data(metadata),
    phyloseq::tax_table(taxonomy),
    phyloseq::phy_tree(tree)
  )

  # ----------------------------------------------------------
  # 8. Validate integrated object
  # ----------------------------------------------------------

  integrated_abundance <- as(
    phyloseq::otu_table(ps),
    "matrix"
  )

  integrated_abundance <- integrated_abundance[
    rownames(abundance),
    colnames(abundance),
    drop = FALSE
  ]

  max_discrepancy <- max(
    abs(integrated_abundance - abundance)
  )

  stopifnot(
    phyloseq::nsamples(ps) == ncol(abundance),
    phyloseq::ntaxa(ps) == nrow(abundance),
    sum(phyloseq::sample_sums(ps)) == sum(abundance),
    max_discrepancy == 0,
    all(phyloseq::sample_sums(ps) > 0),
    all(phyloseq::taxa_sums(ps) > 0)
  )

  # ----------------------------------------------------------
  # 9. Generate computational audit
  # ----------------------------------------------------------

  audit <- data.frame(
    Metric = c(
      "Samples",
      "ASVs",
      "Total_reads",
      "Median_sequencing_depth",
      "Abundance_values",
      "Phylogenetic_tips",
      "Maximum_abundance_discrepancy",
      "Integrity_checks"
    ),
    Value = c(
      phyloseq::nsamples(ps),
      phyloseq::ntaxa(ps),
      sum(phyloseq::sample_sums(ps)),
      median(phyloseq::sample_sums(ps)),
      length(abundance),
      length(tree$tip.label),
      max_discrepancy,
      "PASSED"
    ),
    stringsAsFactors = FALSE
  )

  # ----------------------------------------------------------
  # 10. Export validated object and audit
  # ----------------------------------------------------------

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  saveRDS(
    ps,
    file.path(
      output_dir,
      "synthetic_phyloseq.rds"
    )
  )

  write.csv(
    audit,
    file.path(
      output_dir,
      "synthetic_integration_audit.csv"
    ),
    row.names = FALSE
  )

  writeLines(
    capture.output(sessionInfo()),
    file.path(
      output_dir,
      "session_info.txt"
    )
  )

  checksums <- tools::md5sum(files)

  write.csv(
    data.frame(
      File = basename(names(checksums)),
      MD5 = unname(checksums)
    ),
    file.path(
      output_dir,
      "input_checksums.csv"
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # 11. Return results
  # ----------------------------------------------------------

  print(ps)
  print(audit)

  invisible(
    list(
      phyloseq = ps,
      audit = audit,
      checksums = checksums
    )
  )
}
synthetic_result <- build_synthetic_phyloseq()

ps_synthetic <- synthetic_result$phyloseq

print(ps_synthetic)

print(synthetic_result$audit)
