
# ============================================================
# Synthetic microbiome dataset generator
# Bangiales Microbiome Analysis
# Author: Alejandro Montecinos, PhD
#
# Purpose:
# Generate reproducible artificial microbiome data for
# computational demonstrations and workflow validation.
#
# No original research data are used.
# ============================================================

set.seed(2026)

# ------------------------------------------------------------
# 1. Dependencies
# ------------------------------------------------------------

if (!requireNamespace("ape", quietly = TRUE)) {
  stop("Package 'ape' is required. Run install.packages('ape').")
}

# ------------------------------------------------------------
# 2. Output directory
# Run from the repository root.
# ------------------------------------------------------------

output_dir <- file.path("data", "synthetic")

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 3. Balanced factorial experimental design
# ------------------------------------------------------------

metadata <- expand.grid(
  Compartment = c("Endophytic", "Epiphytic"),
  Host = paste0("Host_", 1:4),
  Site = c("Site_A", "Site_B"),
  Season = c("Season_A", "Season_B"),
  Replicate = 1:4,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

n_samples <- nrow(metadata)
n_asvs <- 200

metadata$SampleID <- sprintf(
  "SYN_%03d",
  seq_len(n_samples)
)

metadata <- metadata[, c(
  "SampleID",
  "Compartment",
  "Host",
  "Site",
  "Season",
  "Replicate"
)]

asv_ids <- sprintf(
  "SYN_ASV_%03d",
  seq_len(n_asvs)
)

# ------------------------------------------------------------
# 4. Simulate microbial abundance data
# ------------------------------------------------------------

baseline <- rgamma(
  n_asvs,
  shape = 0.8,
  rate = 1
)

abundance <- matrix(
  0L,
  nrow = n_asvs,
  ncol = n_samples,
  dimnames = list(
    asv_ids,
    metadata$SampleID
  )
)

for (i in seq_len(n_samples)) {

  probabilities <- baseline * rgamma(
    n_asvs,
    shape = 2,
    rate = 2
  )

  # Artificial compartment-associated variation

  if (metadata$Compartment[i] == "Endophytic") {
    probabilities[1:20] <-
      probabilities[1:20] * 3
  } else {
    probabilities[21:40] <-
      probabilities[21:40] * 3
  }

  # Artificial host-associated variation

  host_index <- match(
    metadata$Host[i],
    paste0("Host_", 1:4)
  )

  host_features <- seq(
    41 + (host_index - 1) * 10,
    50 + (host_index - 1) * 10
  )

  probabilities[host_features] <-
    probabilities[host_features] * 2

  # Artificial site-associated variation

  if (metadata$Site[i] == "Site_A") {
    probabilities[81:90] <-
      probabilities[81:90] * 2
  }

  # Artificial seasonal variation

  if (metadata$Season[i] == "Season_A") {
    probabilities[91:100] <-
      probabilities[91:100] * 1.5
  }

  sequencing_depth <- sample(
    20000:60000,
    size = 1
  )

  abundance[, i] <- as.integer(
    rmultinom(
      n = 1,
      size = sequencing_depth,
      prob = probabilities
    )
  )
}

# ------------------------------------------------------------
# 5. Generate artificial taxonomic classifications
# ------------------------------------------------------------

taxonomy <- data.frame(
  ASV_ID = asv_ids,
  Kingdom = "Bacteria",
  Phylum = paste0(
    "Synthetic_Phylum_",
    rep(1:5, each = 40)
  ),
  Class = paste0(
    "Synthetic_Class_",
    rep(1:10, each = 20)
  ),
  Order = paste0(
    "Synthetic_Order_",
    rep(1:20, each = 10)
  ),
  Family = paste0(
    "Synthetic_Family_",
    rep(1:40, each = 5)
  ),
  Genus = paste0(
    "Synthetic_Genus_",
    seq_len(n_asvs)
  ),
  Species = NA_character_,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 6. Generate an artificial rooted phylogenetic tree
# ------------------------------------------------------------

tree <- ape::rtree(
  n = n_asvs,
  rooted = TRUE,
  tip.label = asv_ids
)

# ------------------------------------------------------------
# 7. Computational integrity checks
# ------------------------------------------------------------

stopifnot(
  n_samples == 128,
  n_asvs == 200,
  nrow(abundance) == n_asvs,
  ncol(abundance) == n_samples,
  !anyDuplicated(metadata$SampleID),
  !anyDuplicated(taxonomy$ASV_ID),
  identical(
    colnames(abundance),
    metadata$SampleID
  ),
  identical(
    rownames(abundance),
    taxonomy$ASV_ID
  ),
  setequal(
    rownames(abundance),
    tree$tip.label
  ),
  all(is.finite(abundance)),
  all(abundance >= 0),
  all(abundance == floor(abundance)),
  all(colSums(abundance) > 0),
  all(rowSums(abundance) > 0),
  ape::is.rooted(tree),
  all(is.finite(tree$edge.length)),
  all(tree$edge.length > 0)
)

# ------------------------------------------------------------
# 8. Export synthetic datasets
# ------------------------------------------------------------

write.csv(
  metadata,
  file.path(output_dir, "synthetic_metadata.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    ASV_ID = rownames(abundance),
    abundance,
    check.names = FALSE
  ),
  file.path(output_dir, "synthetic_asv_table.csv"),
  row.names = FALSE
)

write.csv(
  taxonomy,
  file.path(output_dir, "synthetic_taxonomy.csv"),
  row.names = FALSE
)

ape::write.tree(
  tree,
  file = file.path(
    output_dir,
    "synthetic_tree.nwk"
  )
)

# ------------------------------------------------------------
# 9. Summary report
# ------------------------------------------------------------

cat("\n")
cat("Synthetic microbiome dataset generated\n")
cat("--------------------------------------\n")
cat("Random seed: 2026\n")
cat("Samples:", n_samples, "\n")
cat("ASVs:", n_asvs, "\n")
cat("Total reads:", sum(abundance), "\n")
cat("Median sequencing depth:",
    median(colSums(abundance)), "\n")
cat("Abundance values:", length(abundance), "\n")
cat("Phylogenetic tips:", length(tree$tip.label), "\n")
cat("All integrity checks: PASSED\n")
cat("Output directory:", output_dir, "\n")
cat("--------------------------------------\n")
