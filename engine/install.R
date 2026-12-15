# Rscript install.R [all|check|geo|opls|gsea|immune|ora|expression|model|ms|linkET ...]
args <- commandArgs(TRUE)
groups <- list(limma="limma",geo=c("GEOquery","Biobase"),opls="ropls",gsea="fgsea",
 immune="GSVA",ora=c("clusterProfiler","enrichplot","org.Hs.eg.db"),
 expression=c("limma","DESeq2","edgeR","sva","AnnotationDbi","affy","oligo"),
 model=c("rms","pROC","glmnet","randomForest","ggplot2","ComplexHeatmap"),
 ms=c("xcms","mzR"),linkET="linkET")
if(!length(args)) args <- "all"
stopifnot(all(args %in% c(names(groups),"check","all")))
check <- "check" %in% args
if(check || "all" %in% args) args <- names(groups)
want <- unique(unlist(groups[args],use.names=FALSE))
ok <- function(p) if(check) nzchar(system.file(package=p)) else requireNamespace(p,quietly=TRUE)
if(!check){
 options(repos=c(CRAN="https://cloud.r-project.org"), timeout=max(600,getOption("timeout")))
 if(file.access(.libPaths()[1],2)!=0){
   user <- strsplit(Sys.getenv("R_LIBS_USER"),.Platform$path.sep,fixed=TRUE)[[1]][1]
   stopifnot(!is.na(user),nzchar(user))
   dir.create(user,recursive=TRUE,showWarnings=FALSE)
   .libPaths(c(user,.libPaths()))
 }
 need <- setdiff(want[vapply(want,function(p)!ok(p),logical(1))],"linkET")
 if(length(need)){
   if(!ok("BiocManager")) install.packages("BiocManager")
   tryCatch(BiocManager::install(need,ask=FALSE,update=FALSE),error=function(e) message(conditionMessage(e)))
 }
 if("linkET" %in% want && !ok("linkET")){
   if(!ok("remotes")) install.packages("remotes")
   tryCatch(remotes::install_github("Hy4m/linkET",upgrade="never"),error=function(e) message(conditionMessage(e)))
 }
}
cat(R.version.string,"\n")
for(p in want) cat(p,if(ok(p)) as.character(packageVersion(p)) else "missing","\n")
if(!check && !all(vapply(want,ok,logical(1)))) quit(status=1)
