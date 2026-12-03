# Run through chromatin-vus study or: Rscript --vanilla models.R resolved.json
# Some automated Windows shells omit this value; cli shutdown requires it.
# Restore only a missing variable from R's machine architecture.
if(.Platform$OS.type=='windows' && !nzchar(Sys.getenv('PROCESSOR_ARCHITECTURE'))) {
  machine <- tolower(unname(Sys.info()[['machine']]))
  arch <- switch(machine,'x86-64'='AMD64','x86_64'='AMD64','amd64'='AMD64',
                 'aarch64'='ARM64','arm64'='ARM64','x86'='x86',NA_character_)
  if(is.na(arch)) stop('Windows processor architecture unavailable')
  Sys.setenv(PROCESSOR_ARCHITECTURE=arch)
}
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
cfg <- fromJSON(args[1], simplifyVector=FALSE)
set.seed(if(is.null(cfg$seed)) 20261203L else cfg$seed)
dir.create(cfg$out, recursive=TRUE, showWarnings=FALSE)
read_tsv <- function(p) read.delim(p, check.names=FALSE, stringsAsFactors=FALSE)
write_tsv <- function(d,p) write.table(d,file.path(cfg$out,p),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
fail <- function(ok,msg) if(!isTRUE(ok)) stop(msg,call.=FALSE)

if(cfg$task=='fit') {
  suppressPackageStartupMessages(library(DESeq2))
  m <- read_tsv(cfg$samples)
  fail(all(c('sample','condition','replicate_kind','biological_unit') %in% names(m)), 'Sample metadata columns missing')
  fail(!anyNA(m$sample) && !anyDuplicated(m$sample), 'Duplicate/missing sample IDs')
  fail(all(m$replicate_kind %in% c('biological','technical')), 'replicate_kind must be biological/technical')
  fail(all(!is.na(m$biological_unit) & nzchar(m$biological_unit)), 'biological_unit required')
  if(any(m$replicate_kind=='technical') || anyDuplicated(paste(m$condition,m$biological_unit))) {
    fail(isTRUE(cfg$allow_technical_operational), 'Technical libraries are not biological replicates; explicitly opt into operational historical replay')
    writeLines('Operational model: technical libraries do not estimate independent biological variance.',file.path(cfg$out,'REPLICATION_LIMITATION.txt'))
  }
  if(!is.null(cfg$expected_libraries)) fail(nrow(m)==cfg$expected_libraries, 'Unexpected library count; do not reuse a 28-library cohort as a 26-library model')
  if(!is.null(cfg$expected_conditions)) fail(length(unique(m$condition))==cfg$expected_conditions,'Unexpected condition count')
  if(!is.null(cfg$replicates_per_condition)) fail(all(table(m$condition)==cfg$replicates_per_condition),'Unexpected libraries per condition')
  if(!is.null(cfg$allowed_conditions)) fail(setequal(unique(m$condition),unlist(cfg$allowed_conditions)), 'Condition identities do not match profile')
  rownames(m) <- m$sample
  m$condition <- relevel(factor(m$condition),cfg$reference)
  terms <- unlist(cfg$design_terms)
  fail(length(terms)>0 && tail(terms,1)=='condition' && all(terms %in% names(m)), 'Design must end in condition, with known metadata columns')
  for(v in setdiff(terms,'condition')) m[[v]] <- factor(m[[v]])
  design <- reformulate(terms)
  mm <- model.matrix(design,m)
  fail(qr(mm)$rank==ncol(mm) && nrow(mm)>ncol(mm), 'Confounded/saturated design')
  if(!is.null(cfg$rsem_files)) {
    suppressPackageStartupMessages(library(tximport))
    files <- unlist(cfg$rsem_files)[m$sample]
    fail(length(files)==nrow(m) && !anyNA(files) && all(file.exists(files)), 'RSEM files must match every library')
    # Preserve RSEM effective-length offsets via tximport, rather than treating
    # expected counts or TPM as plain featureCounts data.
    importer <- function(file) {
      z <- read.delim(file, check.names=FALSE)
      fail(all(c('gene_id','expected_count','TPM','effective_length') %in% names(z)), 'Expected RSEM genes.results')
      z$gene_id <- sub('\\.[0-9]+$','',z$gene_id)
      fail(!anyDuplicated(z$gene_id), 'Gene IDs collide after version stripping; resolve explicitly')
      fail(all(is.finite(z$effective_length)), 'Missing RSEM effective length')
      z$effective_length[z$effective_length<=0] <- 1
      z
    }
    txi <- tximport(files,type='rsem',txIn=FALSE,txOut=FALSE,countsFromAbundance='no',importer=importer)
    dds <- DESeqDataSetFromTximport(txi,m,design)
  } else {
    z <- read_tsv(cfg$counts)
    fail(names(z)[1]=='id' && !anyNA(z$id) && !anyDuplicated(z$id), 'Count first column must contain unique id')
    fail(setequal(names(z)[-1],m$sample), 'Counts and sample sheet must contain exactly the same libraries')
    x <- as.matrix(z[,m$sample,drop=FALSE]); rownames(x)<-z$id
    fail(is.numeric(x) && all(is.finite(x)) && all(x>=0) && all(x==floor(x)), 'Use raw integer counts, not normalized values, TPM or unimported RSEM estimates')
    dds <- DESeqDataSetFromMatrix(x,m,design)
  }
  minimum <- if(is.null(cfg$minimum_sum)) 10 else cfg$minimum_sum
  dds <- dds[rowSums(counts(dds))>=minimum,]
  fail(nrow(dds)>1,'No usable features after count filtering')
  if(!is.null(cfg$spikein)) {
    s <- read_tsv(cfg$spikein)
    fail(all(c('sample','aligned_pairs','input_pg') %in% names(s)) && !anyDuplicated(s$sample),'Invalid spike-in table')
    s <- s[match(m$sample,s$sample),]
    fail(all(is.finite(s$aligned_pairs) & s$aligned_pairs>0 & is.finite(s$input_pg) & s$input_pg>0), 'Invalid spike-in recovery/dose')
    fail(!is.null(cfg$spikein_identity) && !is.null(cfg$spikein_reference_sha256), 'Record actual spike-in identity and reference hash; historical ecoli_depth is not evidence of species')
    if(!is.null(cfg$rsem_files)) stop('Do not combine RNA length offsets with CUT&Tag spike factors')
    sf <- s$aligned_pairs/s$input_pg; sf <- sf/mean(sf)
    sizeFactors(dds) <- sf
  }
  dds <- DESeq(dds,quiet=TRUE)
  alpha <- if(is.null(cfg$alpha)) .05 else cfg$alpha
  for(co in cfg$contrasts) {
    fail(co$numerator %in% levels(m$condition) && co$denominator %in% levels(m$condition),'Unknown contrast condition')
    r <- as.data.frame(results(dds,contrast=c('condition',co$numerator,co$denominator),alpha=alpha))
    r$id <- rownames(r)
    write_tsv(r[,c('id',setdiff(names(r),'id'))],paste0(co$name,'.tsv'))
  }
  write_tsv(data.frame(id=rownames(dds)), 'expressed_gene_universe.tsv')
  write_tsv(data.frame(id=rownames(dds),counts(dds,normalized=TRUE),check.names=FALSE),'normalized_counts.tsv')
  write_tsv(data.frame(sample=colnames(dds),size_factor=if(is.null(sizeFactors(dds))) NA_real_ else sizeFactors(dds)),'size_factors.tsv')
  # varianceStabilizingTransformation handles small fixtures; no approximation
  # to VST or PCA is substituted for the documented compositional CUT&Tag PCA.
  vs <- assay(varianceStabilizingTransformation(dds,blind=TRUE))
  corr <- cor(vs,method='spearman')
  write_tsv(data.frame(sample=rownames(corr),corr,check.names=FALSE),'VST_sample_spearman.tsv')
  pcs <- prcomp(t(vs),center=TRUE,scale.=FALSE)
  write_tsv(data.frame(sample=rownames(pcs$x),pcs$x[,seq_len(min(3,ncol(pcs$x))),drop=FALSE]),'RNA_VST_PCA.tsv')
  saveRDS(dds,file.path(cfg$out,'DESeq2_model.rds'))
} else if(cfg$task=='immunofluorescence') {
  suppressPackageStartupMessages(library(multcomp))
  x <- read_tsv(cfg$fields)
  cols <- c('genotype','experiment','field','marker','day','positive','total')
  fail(all(cols %in% names(x)), 'Missing IF field columns')
  fail(!anyNA(x[,cols]) && !anyDuplicated(x[,c('genotype','experiment','field','marker','day')]),'Missing/duplicate field counts')
  fail(all(x$total>0 & x$positive>=0 & x$positive<=x$total & x$total==floor(x$total) & x$positive==floor(x$positive)), 'Invalid cell counts')
  x$percent <- 100*x$positive/x$total
  means <- aggregate(percent~genotype+experiment+marker+day,x,mean)
  write_tsv(means,'experiment_means.tsv')
  tests <- list()
  pdf(file.path(cfg$out,'experiment_level_IF.pdf'),width=7.1,height=3.0)
  for(key in unique(paste(means$marker,means$day,sep='|'))) {
    z <- means[paste(means$marker,means$day,sep='|')==key,]
    z$genotype <- relevel(factor(z$genotype),cfg$reference)
    z$experiment <- factor(z$experiment)
    fail(nlevels(z$experiment)>=2,'At least two independent experiments required')
    fail(all(table(z$experiment,z$genotype)==1),'Incomplete experimental blocks; review design explicitly')
    mm <- model.matrix(~experiment+genotype,z)
    fail(qr(mm)$rank==ncol(mm) && nrow(mm)>ncol(mm),'Insufficient residual degrees of freedom')
    fit <- lm(percent~experiment+genotype,z)
    dun <- summary(glht(fit,linfct=mcp(genotype='Dunnett')))
    tests[[key]] <- data.frame(marker_day=key,contrast=names(dun$test$coefficients),difference=unname(dun$test$coefficients),
                              adjusted_p=as.numeric(dun$test$pvalues),independent_experiments=nlevels(z$experiment))
    mu <- tapply(z$percent,z$genotype,mean); sdv <- tapply(z$percent,z$genotype,sd)
    bp <- barplot(mu,ylim=c(0,max(z$percent,mu+sdv)*1.2),col='#7699B1',las=2,ylab='Marker-positive cells (%)',main=key)
    arrows(bp,mu-sdv,bp,mu+sdv,angle=90,code=3,length=.04)
    points(bp[as.integer(z$genotype)],z$percent,pch=as.integer(z$experiment)+14)
  }
  dev.off()
  write_tsv(do.call(rbind,tests),'Dunnett_experiment_level.tsv')
} else stop('Unknown R task')
writeLines(capture.output(sessionInfo()),file.path(cfg$out,'R_sessionInfo.txt'))
