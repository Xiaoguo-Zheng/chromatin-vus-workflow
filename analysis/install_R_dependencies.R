cran<-c('jsonlite','multcomp','BiocManager')
missing<-cran[!vapply(cran,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
bioc<-c('DESeq2','tximport','AnnotationDbi','org.Hs.eg.db','GO.db')
missing<-bioc[!vapply(bioc,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))BiocManager::install(missing,ask=FALSE,update=FALSE)
print(sapply(c(cran,bioc),function(p)as.character(packageVersion(p))))
