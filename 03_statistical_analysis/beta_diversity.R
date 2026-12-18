# Bangiales | Q1 beta-diversity audit module
# Reconstructed from historical code and verified console outputs.
# Usage: Rscript bangiales_q1_beta.R input.rds new_output_directory
# Audit settings: raw-count Bray, free permutations, spatial median.
# Not a final manuscript analysis: confirm sample identity and exchangeability.

suppressPackageStartupMessages({library(phyloseq); library(vegan)})
run_q1 <- function(input, output, seed = 2026L, nperm = 999L) {
  stopifnot(file.exists(input), !file.exists(output))
  ps <- readRDS(input)
  stopifnot(inherits(ps, 'phyloseq'))
  md <- data.frame(as(sample_data(ps), 'data.frame'))
  x <- as(otu_table(ps), 'matrix')
  if (taxa_are_rows(ps)) x <- t(x)
  required <- c('niche','host','site','season')
  stopifnot(all(required %in% names(md)), nrow(x)==124L,
    ncol(x)==2502L, !anyDuplicated(rownames(x)),
    !anyDuplicated(colnames(x)), !anyDuplicated(rownames(md)),
    setequal(rownames(x),rownames(md)), all(is.finite(x)),
    all(x>=0), all(x==floor(x)), all(rowSums(x)>0),
    sum(x)==6384200)
  md <- md[rownames(x),,drop=FALSE]
  stopifnot(all(complete.cases(md[,required])),
    setequal(md$niche,c('Endophytic','Epiphytic')),
    !any(rownames(x) %in% c('E-12','E-42','F-12','F-42')))
  tr <- phy_tree(ps)
  stopifnot(!anyDuplicated(tr$tip.label),
    setequal(tr$tip.label,colnames(x)), ape::is.rooted(tr),
    !is.null(tr$edge.length), all(is.finite(tr$edge.length)),
    all(tr$edge.length>=0))
  set.seed(seed)
  results <- list()
  for (comp in c('Endophytic','Epiphytic')) {
    ids <- rownames(md)[md$niche==comp]
    m <- x[ids,,drop=FALSE]
    m <- m[,colSums(m)>0,drop=FALSE]
    z <- md[ids,,drop=FALSE]
    for (v in required[-1]) z[[v]] <- factor(z[[v]])
    z <- droplevels(z)
    stopifnot(nrow(m)==62L, identical(rownames(m),rownames(z)),
      nlevels(z$host)==4L,nlevels(z$site)==2L,nlevels(z$season)==2L,
      qr(model.matrix(~host+site+season,z))$rank==6L)
    d <- vegdist(m,method='bray')
    p <- adonis2(d~host+site+season,data=z,permutations=nperm,by='margin')
    dispersion <- setNames(lapply(required[-1],function(v) {
      permutest(betadisper(d,z[[v]],type='median'),permutations=nperm)
    }),required[-1])
    hel <- decostand(m,method='hellinger')
    vp <- varpart(hel,~host,~site+season,data=z)
    fr <- vp$part$indfract
    keys <- c('[a]','[b]','[c]','[d]')
    ix <- vapply(keys,function(k) {
      i <- which(startsWith(rownames(fr),k)); stopifnot(length(i)==1L); i
    },integer(1))
    fractions <- setNames(fr$Adj.R.squared[ix],c('host_pure','environment_pure','shared','residual'))
    stopifnot(all(is.finite(fractions)),abs(sum(fractions)-1)<1e-8)
    results[[comp]] <- list(distance=d,permanova=p,permdisp=dispersion,
      varpart=vp,fractions=fractions,metadata=z)
  }
  dir.create(output,recursive=TRUE)
  for (comp in names(results)) {
    r <- results[[comp]]
    write.csv(as.data.frame(r$permanova),file.path(output,paste0(comp,'_permanova.csv')))
    tab <- do.call(rbind,lapply(names(r$permdisp),function(v) {
      data.frame(factor=v,as.data.frame(r$permdisp[[v]]$tab),row.names=NULL)
    }))
    write.csv(tab,file.path(output,paste0(comp,'_permdisp.csv')),row.names=FALSE)
    write.csv(data.frame(fraction=names(r$fractions),adjusted_R2=unname(r$fractions)),
      file.path(output,paste0(comp,'_varpart.csv')),row.names=FALSE)
  }
  saveRDS(results,file.path(output,'q1_results.rds'))
  writeLines(c(paste('Input:',normalizePath(input)),paste('MD5:',tools::md5sum(input)),
    paste('Seed:',seed),paste('Permutations:',nperm),'Bray: raw counts; permutations: free',
    'PERMDISP: spatial median; varpart: Hellinger RDA',
    'Status: audit, not final manuscript inference',capture.output(sessionInfo())),
    file.path(output,'provenance.txt'))
  message('Q1 audit completed: ',output)
  invisible(results)
}
if (!interactive() && sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if(length(args)!=2L) stop('Usage: Rscript bangiales_q1_beta.R input.rds new_output_directory')
  run_q1(args[1],args[2])
}
