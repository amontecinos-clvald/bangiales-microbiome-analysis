# Indicator association analysis: Bangiales microbiome
# Version 0.2: independent ASV seeds verified against archived results.
# Family permutation results require separate validation.
run_indval <- function(input, output, family_workspace = NULL,
                       seed = 123L, nperm = 9999L, prevalence = 0,
                       alpha = 0.05, reference = NULL) {
  for (pkg in c('phyloseq','indicspecies','permute')) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop('Missing package: ', pkg)
  }
  stopifnot(file.exists(input), !file.exists(output),
            prevalence >= 0, prevalence <= 1, alpha > 0, alpha < 1,
            nperm >= 1, nperm == as.integer(nperm))
  ps <- readRDS(input)
  stopifnot(inherits(ps,'phyloseq'))
  matrix_data <- function(p) {
    x <- as(phyloseq::otu_table(p), 'matrix')
    if (phyloseq::taxa_are_rows(p)) x <- t(x)
    md <- data.frame(as(phyloseq::sample_data(p),'data.frame'))
    stopifnot(!anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)),
              !anyDuplicated(rownames(md)), setequal(rownames(x),rownames(md)),
              all(is.finite(x)), all(x >= 0), all(rowSums(x)>0),
              'host' %in% names(md))
    md <- md[rownames(x),,drop=FALSE]
    stopifnot(!anyNA(md$host), identical(rownames(x),rownames(md)))
    list(x=x, md=md)
  }
  d <- matrix_data(ps)
  stopifnot('niche' %in% names(d$md), !anyNA(d$md$niche),
            setequal(unique(as.character(d$md$niche)),c('Endophytic','Epiphytic')))
  fit_one <- function(x, host, single, label) {
    stopifnot(nlevels(host)==4L, ncol(x)>0, length(host)==nrow(x))
    message('Running ',label,' (',ncol(x),' features)')
    # Reset the seed for each fit; family seed is a documented new convention.
    set.seed(seed)
    fit <- indicspecies::multipatt(x, cluster=host, func='IndVal.g',
                   duleg=single, control=permute::how(nperm=nperm))
    tab <- fit$sign
    stopifnot(setequal(rownames(tab),colnames(x)))
    tab$feature <- rownames(tab)
    tab$p_BH <- stats::p.adjust(tab$p.value, method='BH')
    tab$significant_BH <- !is.na(tab$p_BH) & tab$p_BH < alpha
    tab$significant_raw <- !is.na(tab$p.value) & tab$p.value < alpha
    list(fit=fit, table=tab, summary=data.frame(analysis=label,
         samples=nrow(x), features=ncol(x), valid_p=sum(!is.na(tab$p.value)),
         raw_significant=sum(tab$significant_raw), BH_significant=sum(tab$significant_BH)))
  }
  results <- list()
  for (n in c('Endophytic','Epiphytic')) {
    keep <- d$md$niche == n
    x <- d$x[keep,,drop=FALSE]
    # Normalize before filtering to preserve original library denominators.
    x <- sweep(x,1,rowSums(x),'/')
    x <- x[,colSums(x)>0 & colMeans(x>0)>=prevalence,drop=FALSE]
    host <- factor(as.character(d$md$host[keep]))
    results[[paste0('ASV_',n)]] <- fit_one(x,host,FALSE,paste0('ASV_',n))
  }
  if (!is.null(family_workspace)) {
    e <- new.env(parent=emptyenv())
    load(family_workspace,envir=e)
    for (n in c('Endophytic','Epiphytic')) {
      key <- if (n=='Endophytic') 'ps_endo_family_rel' else 'ps_epi_family_rel'
      if (!exists(key,envir=e,inherits=FALSE)) stop('Missing archived object: ',key)
      f <- matrix_data(get(key,envir=e,inherits=FALSE))
      stopifnot(setequal(rownames(f$x),rownames(d$x)[d$md$niche==n]),
                all(as.character(f$md$host)==as.character(d$md[rownames(f$x),'host'])))
      x <- f$x[,colSums(f$x)>0,drop=FALSE]
      # Use archived family abundances, without re-aggregation or renormalization.
      results[[paste0('Family_',n)]] <- fit_one(x,factor(f$md$host),TRUE,paste0('Family_',n))
    }
  }
  comparison <- NULL
  if (!is.null(reference)) {
    old <- readRDS(reference)
    comparison <- do.call(rbind,lapply(c('Endophytic','Epiphytic'),function(n) {
      a <- results[[paste0('ASV_',n)]]$fit$sign
      b <- old[[if(n=='Endophytic') 'endo' else 'epi']]$sign
      same <- setequal(rownames(a),rownames(b))
      if (!same) return(data.frame(niche=n,same_features=FALSE,max_stat_diff=NA_real_,same_index=NA,same_p=NA))
      b <- b[rownames(a),,drop=FALSE]
      data.frame(niche=n,same_features=TRUE,max_stat_diff=max(abs(a$stat-b$stat),na.rm=TRUE),
                 same_index=isTRUE(all.equal(a$index,b$index)),same_p=isTRUE(all.equal(a$p.value,b$p.value)))
    }))
  }
  dir.create(output,recursive=TRUE)
  for (k in names(results)) utils::write.csv(results[[k]]$table,file.path(output,paste0(k,'.csv')),row.names=FALSE)
  summary <- do.call(rbind,lapply(results,function(z) z$summary))
  utils::write.csv(summary,file.path(output,'summary.csv'),row.names=FALSE)
  if (!is.null(comparison)) utils::write.csv(comparison,file.path(output,'reference_comparison.csv'),row.names=FALSE)
  saveRDS(results,file.path(output,'indval_results.rds'))
  writeLines(c(paste('Input MD5:',tools::md5sum(input)),paste('Seed per fit:',seed),
               paste('Permutations:',nperm),paste('ASV prevalence:',prevalence),
               paste('Alpha:',alpha),'BH applied separately to each analysis using nonmissing p-values.',
               'Free permutations; associations are not adjusted for site or season.',
               'Family analysis uses archived matrices; BH is an additional output.',
               'Seed reset before every fit; ASV convention verified in local diagnostic.',
               'Family seed is a new convention; historical family p-values not verified.',
               capture.output(sessionInfo())),file.path(output,'provenance.txt'))
  print(summary)
  if (!is.null(comparison)) print(comparison)
  invisible(list(results=results,summary=summary,comparison=comparison))
}
