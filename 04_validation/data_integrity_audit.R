# Data integrity and version audit for phyloseq count datasets.
# Reconstructed portfolio module; no statistical inference is performed.
run_data_audit <- function(input, output, previous = NULL,
                           expected_samples = 124L, expected_taxa = 2502L,
                           expected_reads = 6384200) {
  stopifnot(requireNamespace('phyloseq', quietly = TRUE),
            requireNamespace('ape', quietly = TRUE), file.exists(input),
            !file.exists(output))
  extract <- function(path) {
    p <- readRDS(path)
    stopifnot(inherits(p, 'phyloseq'))
    x <- as(phyloseq::otu_table(p), 'matrix')
    if (phyloseq::taxa_are_rows(p)) x <- t(x)
    m <- data.frame(as(phyloseq::sample_data(p), "data.frame"),
                    stringsAsFactors = FALSE)
    stopifnot(identical(class(m), "data.frame"))
    list(p = p, x = x, m = m)
  }
  z <- extract(input); x <- z$x; m <- z$m
  tr <- phyloseq::phy_tree(z$p, errorIfNULL = FALSE)
  required <- c('niche', 'host', 'site', 'season')
  metadata_ok <- all(required %in% names(m)) &&
    all(vapply(required, function(k) {
      v <- m[[k]]
      length(v) == nrow(m) && all(!is.na(v) & nzchar(trimws(as.character(v))))
    }, logical(1)))
  checks <- c(expected_samples = nrow(x) == expected_samples,
              expected_taxa = ncol(x) == expected_taxa,
              expected_reads = isTRUE(sum(x) == expected_reads),
              unique_sample_ids = !anyDuplicated(rownames(x)),
              unique_taxon_ids = !anyDuplicated(colnames(x)),
              unique_metadata_ids = !anyDuplicated(rownames(m)),
              sample_id_match = setequal(rownames(x), rownames(m)),
              sample_order_match = identical(rownames(x), rownames(m)),
              no_missing_counts = !anyNA(x),
              finite_counts = all(is.finite(x)),
              nonnegative_counts = isTRUE(all(x >= 0)),
              integer_counts = isTRUE(all(x == floor(x))),
              no_empty_samples = isTRUE(all(rowSums(x) > 0)),
              no_empty_taxa = isTRUE(all(colSums(x) > 0)),
              required_metadata_complete = metadata_ok,
              tree_present = !is.null(tr),
              unique_tree_tips = !is.null(tr) && !anyDuplicated(tr$tip.label),
              tree_taxa_match = !is.null(tr) && setequal(tr$tip.label, colnames(x)),
              tree_rooted = !is.null(tr) && ape::is.rooted(tr),
              valid_branch_lengths = !is.null(tr) && !is.null(tr$edge.length) &&
                length(tr$edge.length) == nrow(tr$edge) && all(is.finite(tr$edge.length) & tr$edge.length >= 0))
  audit <- data.frame(check = names(checks), passed = unname(checks))
  version <- NULL; removed <- NULL; added <- NULL
  if (!is.null(previous)) {
    stopifnot(file.exists(previous))
    old <- extract(previous)$x
    stopifnot(!anyDuplicated(rownames(old)), !anyDuplicated(colnames(old)))
    ids <- intersect(rownames(x), rownames(old)); taxa <- intersect(colnames(x), colnames(old))
    stopifnot(length(ids) > 0, length(taxa) > 0)
    delta <- x[ids, taxa, drop = FALSE] - old[ids, taxa, drop = FALSE]
    removed <- setdiff(rownames(old), rownames(x)); added <- setdiff(rownames(x), rownames(old))
    version <- data.frame(previous_samples = nrow(old), current_samples = nrow(x),
      previous_taxa = ncol(old), current_taxa = ncol(x), previous_reads = sum(old), current_reads = sum(x),
      removed_samples = length(removed), added_samples = length(added),
      removed_taxa = length(setdiff(colnames(old), colnames(x))),
      added_taxa = length(setdiff(colnames(x), colnames(old))),
      shared_cells = length(delta), changed_cells = sum(delta != 0), max_absolute_difference = max(abs(delta)))
  }
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(output))
  write <- function(d, name) utils::write.csv(d, file.path(output, name), row.names = FALSE)
  write(audit, 'integrity_checks.csv')
  write(data.frame(samples = nrow(x), taxa = ncol(x), reads = sum(x),
                   median_reads = median(rowSums(x))), 'dataset_summary.csv')
  write(data.frame(sample = rownames(x), reads = rowSums(x)), 'sample_read_depth.csv')
  if (metadata_ok) write(as.data.frame(do.call(table, as.list(m[required]))), 'sampling_design.csv')
  if (!is.null(version)) {
    write(version, 'version_comparison.csv')
    write(data.frame(sample = c(removed, added), status = c(rep('removed', length(removed)), rep('added', length(added)))), 'sample_version_changes.csv')
  }
  paths <- c(input, previous)
  writeLines(c(paste('Input:', basename(paths), 'MD5:', unname(tools::md5sum(paths))),
               paste('All integrity checks passed:', all(checks)),
               'Version comparison concerns shared count cells only; biological identity is not established.',
               capture.output(sessionInfo())), file.path(output, 'provenance.txt'))
  if (!all(checks)) warning('Integrity checks failed; inspect integrity_checks.csv before downstream analysis.')
  invisible(list(checks = audit, version = version, passed = all(checks)))
}
