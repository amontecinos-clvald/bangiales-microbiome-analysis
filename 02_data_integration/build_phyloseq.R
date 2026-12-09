# Reconstructed integration workflow; not an archived historical script.
# Metadata and exclusion lists are supplied explicitly by the analyst.
build_phyloseq <- function(export_dir, metadata, output, sample_id = "SampleID",
                           exclude_samples = character(), reference = NULL) {
  for (pkg in c("phyloseq", "ape")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)
  }
  paths <- c(counts = file.path(export_dir, "table/otu_table.tsv"),
             taxonomy = file.path(export_dir, "taxonomy/taxonomy.tsv"),
             tree = file.path(export_dir, "tree/tree.nwk"), metadata = metadata)
  stopifnot(all(file.exists(paths)), !file.exists(output))
  if (!is.null(reference)) stopifnot(file.exists(reference))
  read_tsv <- function(path, skip = 0L) read.delim(path, skip = skip,
    check.names = FALSE, stringsAsFactors = FALSE, comment.char = "", quote = "",
    colClasses = "character")
  ids_ok <- function(x) !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  first <- readLines(paths[["counts"]], n = 1L)
  counts <- read_tsv(paths[["counts"]], as.integer(startsWith(first, "# Constructed")))
  stopifnot(ncol(counts) > 1L, ids_ok(counts[[1]]), ids_ok(names(counts)[-1]))
  mat <- matrix(as.numeric(as.matrix(counts[-1])), nrow = nrow(counts),
                dimnames = list(counts[[1]], names(counts)[-1]))
  stopifnot(all(is.finite(mat)), all(mat >= 0), all(mat == floor(mat)))
  tax <- read_tsv(paths[["taxonomy"]])
  stopifnot(all(c("Feature ID", "Taxon") %in% names(tax)), ids_ok(tax[["Feature ID"]]))
  meta <- read_tsv(paths[["metadata"]])
  stopifnot(sample_id %in% names(meta), ids_ok(meta[[sample_id]]))
  rownames(meta) <- meta[[sample_id]]
  tree <- ape::read.tree(paths[["tree"]])
  stopifnot(inherits(tree, "phylo"), ids_ok(tree$tip.label), ape::is.rooted(tree),
            !is.null(tree$edge.length), all(is.finite(tree$edge.length)), all(tree$edge.length >= 0))
  stopifnot(all(colnames(mat) %in% rownames(meta)),
            all(rownames(mat) %in% tax[["Feature ID"]]),
            all(rownames(mat) %in% tree$tip.label),
            all(exclude_samples %in% colnames(mat)))
  audit <- data.frame(stage = character(), samples = integer(), features = integer(), reads = numeric())
  record <- function(stage, x) data.frame(stage = stage, samples = ncol(x), features = nrow(x), reads = sum(x))
  audit <- rbind(audit, record("input", mat))
  tax <- tax[match(rownames(mat), tax[["Feature ID"]]), , drop = FALSE]
  stopifnot(!anyNA(tax$Taxon), all(nzchar(tax$Taxon)))
  organelle <- grepl("chloroplast|mitochondri", tax$Taxon, ignore.case = TRUE)
  removed <- data.frame(feature_id = rownames(mat)[organelle], reads = rowSums(mat)[organelle], taxonomy = tax$Taxon[organelle])
  mat <- mat[!organelle, !colnames(mat) %in% exclude_samples, drop = FALSE]
  audit <- rbind(audit, record("after_explicit_filters", mat))
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  stopifnot(nrow(mat) >= 2L, ncol(mat) > 0L, all(colSums(mat) > 0))
  meta <- meta[colnames(mat), , drop = FALSE]
  required <- c("host", "site", "season", "niche")
  stopifnot(all(required %in% names(meta)), all(vapply(meta[required], function(x) all(!is.na(x) & nzchar(trimws(x))), logical(1))))
  tax <- tax[match(rownames(mat), tax[["Feature ID"]]), , drop = FALSE]
  # SILVA rank prefixes: preserve unassigned ranks as NA.
  ranks <- c(d = "Domain", k = "Kingdom", p = "Phylum", c = "Class", o = "Order", f = "Family", g = "Genus", s = "Species")
  tm <- matrix(NA_character_, nrow(mat), length(ranks), dimnames = list(rownames(mat), unname(ranks)))
  for (i in seq_len(nrow(tm))) {
    for (token in trimws(strsplit(tax$Taxon[i], ";", fixed = TRUE)[[1]])) {
      if (!grepl("^[dkpcofgs]__", token)) next
      rank <- unname(ranks[substr(token, 1, 1)])
      value <- substring(token, 4)
      if (nzchar(value)) tm[i, rank] <- value
    }
  }
  if (all(is.na(tm))) stop("Unsupported taxonomy format: expected SILVA rank prefixes")
  tree <- ape::keep.tip(tree, rownames(mat))
  stopifnot(ape::is.rooted(tree), setequal(tree$tip.label, rownames(mat)))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(mat, taxa_are_rows = TRUE),
    phyloseq::tax_table(tm), phyloseq::sample_data(meta), phyloseq::phy_tree(tree))
  observed <- as(phyloseq::otu_table(ps), "matrix")
  stopifnot(setequal(rownames(observed), rownames(mat)), setequal(colnames(observed), colnames(mat)),
            all(observed[rownames(mat), colnames(mat), drop = FALSE] == mat))
  audit <- rbind(audit, record("final", mat))
  comparison <- NULL
  if (!is.null(reference)) {
    ref <- readRDS(reference)
    stopifnot(inherits(ref, "phyloseq"))
    rm <- as(phyloseq::otu_table(ref), "matrix")
    if (!phyloseq::taxa_are_rows(ref)) rm <- t(rm)
    shared_taxa <- intersect(rownames(mat), rownames(rm)); shared_samples <- intersect(colnames(mat), colnames(rm))
    delta <- mat[shared_taxa, shared_samples, drop = FALSE] - rm[shared_taxa, shared_samples, drop = FALSE]
    comparison <- data.frame(same_taxa = setequal(rownames(mat), rownames(rm)),
      same_samples = setequal(colnames(mat), colnames(rm)), shared_cells = length(delta),
      changed_cells = sum(delta != 0), max_abs_difference = if (length(delta)) max(abs(delta)) else NA_real_)
  }
  if (!dir.create(output, recursive = TRUE)) stop("Cannot create output directory")
  saveRDS(ps, file.path(output, "phyloseq.rds"))
  write.csv(audit, file.path(output, "integration_audit.csv"), row.names = FALSE)
  write.csv(removed, file.path(output, "removed_organelles.csv"), row.names = FALSE)
  write.csv(data.frame(sample_id = exclude_samples), file.path(output, "excluded_samples.csv"), row.names = FALSE)
  if (!is.null(comparison)) write.csv(comparison, file.path(output, "reference_comparison.csv"), row.names = FALSE)
  writeLines(c("Reconstructed workflow", capture.output(tools::md5sum(c(paths, reference))),
               capture.output(sessionInfo())), file.path(output, "provenance.txt"))
  invisible(ps)
}
