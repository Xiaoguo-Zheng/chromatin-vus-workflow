# Freeze GOALL, Ensembl-to-Entrez mappings and GO terms for reproducible local ORA.
# Rscript export_gene_sets.R expressed_gene_universe.tsv OUT
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db);library(GO.db)})
a<-commandArgs(trailingOnly=TRUE);stopifnot(length(a)==2)
u<-read.delim(a[1]); stopifnot('gene_id'%in%names(u)||'id'%in%names(u))
ids<-as.character(u[[1]]); ids<-sub('\\.[0-9]+$','',ids);stopifnot(!anyDuplicated(ids))
dir.create(a[2],recursive=TRUE,showWarnings=FALSE)
map<-suppressMessages(select(org.Hs.eg.db,keys=ids,keytype='ENSEMBL',columns=c('ENTREZID','SYMBOL')))
symbols<-unique(map[!is.na(map$SYMBOL),c('ENSEMBL','SYMBOL')])
symbols<-symbols[order(symbols$ENSEMBL,symbols$SYMBOL),]
symbols<-symbols[!duplicated(symbols$ENSEMBL),]; names(symbols)<-c('gene_id','symbol')
write.table(symbols,file.path(a[2],'gene_symbols.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
mapping<-unique(na.omit(map[,c('ENSEMBL','ENTREZID')]))
names(mapping)<-c('gene_id','analysis_id')
write.table(mapping,file.path(a[2],'Ensembl_Entrez.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
ann<-suppressMessages(select(org.Hs.eg.db,keys=unique(mapping$analysis_id),keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL')))
ann<-unique(ann[!is.na(ann$GOALL),])
neuro<-c('GO:0007399','GO:0022008','GO:0048699','GO:0030182','GO:0048666','GO:0031175','GO:0048812','GO:0007409','GO:0061564','GO:0016358','GO:0050808')
neuro_ids<-unique(ann$ENTREZID[ann$GOALL%in%neuro & ann$ONTOLOGYALL=='BP'])
z<-unique(map[map$ENTREZID%in%neuro_ids & !is.na(map$SYMBOL),c('ENSEMBL','SYMBOL')])
z<-z[order(z$ENSEMBL,z$SYMBOL),];z<-z[!duplicated(z$ENSEMBL),];names(z)<-c('gene_id','symbol')
write.table(z,file.path(a[2],'neuro_GOALL_genes.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
for(ontology in c('BP','CC','MF')){
  sub<-ann[ann$ONTOLOGYALL==ontology,]
  sets<-split(sub$ENTREZID,sub$GOALL)
  desc<-suppressMessages(select(GO.db,keys=names(sets),keytype='GOID',columns='TERM'))
  names_desc<-setNames(desc$TERM,desc$GOID)
  lines<-vapply(names(sets),function(term)paste(c(term,gsub('[\t\n]',' ',names_desc[term]),sort(unique(sets[[term]]))),collapse='\t'),character(1))
  writeLines(lines,file.path(a[2],paste0('GO_',ontology,'.gmt')))
}
writeLines(capture.output(sessionInfo()),file.path(a[2],'annotation_sessionInfo.txt'))
# Reactome / MSigDB terms must be frozen separately in Entrez-ID GMT format;
# do not label different database versions as the historical source.
