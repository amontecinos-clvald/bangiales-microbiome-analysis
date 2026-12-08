# Bangiales | Alpha diversity analysis
# Reconstructed from manuscript methods and historical R code.
# Root inclusion must be confirmed against archived results.
# Sensitivity summaries are proposed audit outputs, not recovered original code.
run_alpha <- function(input, output, include_root, seed = 2026L,
                      nperm = 9999L, depth = 10000L, repeats = 100L) {
  packages <- c('phyloseq','vegan','ape','picante','permuco','rstatix')
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop('Missing packages: ', paste(missing, collapse=', '))
  stopifnot(file.exists(input), !file.exists(output),
            is.logical(include_root), length(include_root)==1L,
            !is.na(include_root), nperm>0, depth>0, repeats>0)
  ps <- readRDS(input)
  stopifnot(inherits(ps,'phyloseq'))
  x <- as(phyloseq::otu_table(ps),'matrix')
  if (phyloseq::taxa_are_rows(ps)) x <- t(x)
  md <- data.frame(as(phyloseq::sample_data(ps),'data.frame'))
  fields <- c('niche','host','site','season')
  stopifnot(all(fields %in% names(md)), !anyDuplicated(rownames(x)),
            !anyDuplicated(colnames(x)), !anyDuplicated(rownames(md)),
            setequal(rownames(x),rownames(md)), all(is.finite(x)),
            all(x>=0), all(x==floor(x)), all(rowSums(x)>0))
  md <- md[rownames(x),fields,drop=FALSE]
  stopifnot(all(complete.cases(md)),
            setequal(md$niche,c('Endophytic','Epiphytic')))
  md[] <- lapply(md,factor)
  tr <- phyloseq::phy_tree(ps)
  stopifnot(ape::is.rooted(tr), !anyDuplicated(tr$tip.label),
            setequal(tr$tip.label,colnames(x)), !is.null(tr$edge.length),
            all(is.finite(tr$edge.length)), all(tr$edge.length>=0))
  metrics <- function(m) {
    pd <- picante::pd(m,tr,include.root=include_root)
    stopifnot(setequal(rownames(pd),rownames(m)))
    a <- data.frame(Observed=rowSums(m>0), Shannon=vegan::diversity(m),
                    Faith_PD=pd[rownames(m),'PD'],row.names=rownames(m))
    stopifnot(all(is.finite(as.matrix(a))))
    a
  }
  a <- metrics(x)
  ref <- phyloseq::estimate_richness(ps,measures=c('Observed','Shannon'))
  # Reconcile syntactic sample names without relying on row position.
  original_ids <- rownames(a)
  ref_ids <- rownames(ref)
  stopifnot(!anyDuplicated(original_ids), !anyDuplicated(ref_ids))
  if (!setequal(original_ids, ref_ids)) {
    normalized_ids <- make.names(original_ids)
    stopifnot(!anyDuplicated(normalized_ids),
              setequal(normalized_ids, ref_ids))
    id_map <- setNames(original_ids, normalized_ids)
    rownames(ref) <- unname(id_map[ref_ids])
  }
  stopifnot(setequal(rownames(ref), original_ids))
  ref <- ref[original_ids, , drop=FALSE]
  stopifnot(identical(rownames(ref), original_ids))
  stopifnot(setequal(rownames(ref),rownames(a)),
    isTRUE(all.equal(unname(as.matrix(a[,1:2])),
      unname(as.matrix(ref[rownames(a),c('Observed','Shannon')])),tolerance=1e-10)))
  dat <- cbind(md,a)
  dat$group <- interaction(dat$host,dat$niche,drop=TRUE)
  dat$reads <- rowSums(x)
  old <- options(contrasts=c('contr.sum','contr.poly'))
  on.exit(options(old),add=TRUE)
  set.seed(seed)
  kw <- dunn <- models <- list()
  for (metric in names(a)) {
    f <- reformulate('group',metric)
    kw[[metric]] <- stats::kruskal.test(f,data=dat)
    dunn[[metric]] <- rstatix::dunn_test(dat,f,p.adjust.method='BH')
    for (comp in levels(dat$niche)) {
      z <- droplevels(dat[dat$niche==comp,,drop=FALSE])
      f <- reformulate(c('host','site','season'),metric)
      mm <- stats::model.matrix(f,z)
      stopifnot(qr(mm)$rank==ncol(mm), nrow(mm)>ncol(mm))
      # aovperm uses Type III tests for fixed effects; sum contrasts above.
      models[[paste(metric,comp,sep='_')]] <- permuco::aovperm(
        f,data=z,np=nperm,method='freedman_lane')
    }
  }
  # Fixed eligible subset for baseline and all rarefaction replicates.
  eligible <- rowSums(x)>=depth
  stopifnot(sum(eligible)>1L, all(table(md$niche[eligible])>1L))
  sub <- x[eligible,,drop=FALSE]
  baseline <- a[rownames(sub),,drop=FALSE]
  stability <- vector('list',repeats)
  rare_metrics <- vector('list',repeats)
  for (i in seq_len(repeats)) {
    r <- vegan::rrarefy(sub,sample=depth)
    stopifnot(all(rowSums(r)==depth))
    b <- metrics(r)
    rare_metrics[[i]] <- data.frame(replicate=i,sample=rownames(b),b,row.names=NULL)
    stability[[i]] <- do.call(rbind,lapply(levels(md$niche),function(comp) {
      ids <- rownames(sub)[md[rownames(sub),'niche']==comp]
      data.frame(replicate=i,niche=comp,metric=names(a),
        spearman=vapply(names(a),function(k) {
          u <- baseline[ids,k]; v <- b[ids,k]
          if (length(unique(u))<2L || length(unique(v))<2L) return(NA_real_)
          stats::cor(u,v,method='spearman')
        },numeric(1)))
    }))
  }
  dir.create(output,recursive=TRUE)
  stopifnot(dir.exists(output))
  write.csv(dat,file.path(output,'alpha_metrics.csv'))
  write.csv(data.frame(sample=rownames(x),reads=rowSums(x),eligible=eligible),
            file.path(output,'rarefaction_eligibility.csv'),row.names=FALSE)
  for (k in names(kw)) {
    capture.output(kw[[k]],file=file.path(output,paste0(k,'_KW.txt')))
    write.csv(dunn[[k]],file.path(output,paste0(k,'_Dunn.csv')),row.names=FALSE)
  }
  for (k in names(models)) capture.output(summary(models[[k]]),
    file=file.path(output,paste0(k,'_permutation.txt')))
  write.csv(do.call(rbind,rare_metrics),file.path(output,'rarefaction_metrics.csv'),row.names=FALSE)
  write.csv(do.call(rbind,stability),file.path(output,'rarefaction_rank_stability.csv'),row.names=FALSE)
  result <- list(metrics=dat,kw=kw,dunn=dunn,models=models,stability=stability)
  saveRDS(result,file.path(output,'alpha_results.rds'))
  capture.output(list(input_md5=tools::md5sum(input),seed=seed,nperm=nperm,
    include_root=include_root,depth=depth,repeats=repeats,eligible=sum(eligible),
    note='Pooled tests exploratory; free permutations within compartments; sensitivity rank summaries proposed.'),
    sessionInfo(),file=file.path(output,'provenance.txt'))
  invisible(result)
}
