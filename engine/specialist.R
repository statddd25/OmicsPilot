args <- commandArgs(TRUE)
if(length(args)<1) stop("check | limma | geo | opls | gsea | immune | ora")
mode <- args[1]
pkgs <- c(limma="limma",geo="GEOquery",opls="ropls",gsea="fgsea",immune="GSVA",ora="clusterProfiler")
if(mode=="check"){
  for(p in unique(c(pkgs,"limma","DESeq2","rms","linkET"))) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "missing","\n")
  quit()
}
stopifnot(mode %in% names(pkgs))
native <- requireNamespace(pkgs[[mode]],quietly=TRUE)
if(!native && !mode %in% c("gsea","ora")) stop("Required R package missing: ",pkgs[[mode]])
if(!native) {
  script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
  source(file.path(dirname(script),"portable.R"))
}
options(mc.cores=1)
if(requireNamespace("BiocParallel",quietly=TRUE)) BiocParallel::register(BiocParallel::SerialParam())
set.seed(42)
write <- function(x,f) write.table(x,f,sep="\t",quote=FALSE,col.names=NA)
mat <- function(f) { a <- read.delim(f,check.names=FALSE,colClasses="character",row.names=NULL); stopifnot(!anyDuplicated(a[[1]])); x <- as.matrix(a[,-1,drop=FALSE]); storage.mode(x) <- "double"; rownames(x) <- a[[1]]; x }
if(mode=="limma"){
  x <- mat(args[2])
  m <- read.delim(args[3],row.names=1,colClasses="character",check.names=FALSE)
  stopifnot(setequal(colnames(x),rownames(m)),all(is.finite(x)))
  m <- m[colnames(x),,drop=FALSE]
  m$group <- factor(m$group,levels=c("0","1"))
  design <- if("batch" %in% names(m) && length(unique(m$batch))>1) model.matrix(~group+batch,m) else model.matrix(~group,m)
  stopifnot(qr(design)$rank==ncol(design),nrow(design)==ncol(x))
  fit <- limma::eBayes(limma::lmFit(x,design))
  p <- fit$p.value[,2]
  result <- data.frame(feature_id=rownames(x),log2FC=fit$coefficients[,2],stat=fit$t[,2],p=p,FDR=p.adjust(p,"BH"))
  write.table(result[order(p),],"differential.tsv",row.names=FALSE,sep="\t",quote=FALSE)
} else if(mode=="geo"){
  stopifnot(grepl("^GSE[0-9]+$",args[2]))
  obj <- GEOquery::getGEO(args[2],GSEMatrix=TRUE,destdir=getwd())
  for(i in seq_along(obj)){
    write(Biobase::exprs(obj[[i]]),paste0("matrix",i,".tsv"))
    write(Biobase::pData(obj[[i]]),paste0("metadata",i,".tsv"))
  }
} else if(mode=="opls"){
  x <- t(mat(args[2]))
  m <- read.delim(args[3],row.names=1,colClasses="character")
  stopifnot(setequal(rownames(x),rownames(m)),all(is.finite(x)),!anyDuplicated(rownames(x)))
  y <- factor(m[rownames(x),"group"])
  stopifnot(!anyNA(y),nlevels(y)==2,min(table(y))>=7)
  suppressPackageStartupMessages(library(ropls))
  pdf("opls.pdf")
  fit <- ropls::opls(x,y,predI=1,orthoI=NA,permI=200,crossvalI=7)
  methods::show(fit)
  diagnostics <- ropls::getSummaryDF(fit)
  write(diagnostics,"model.tsv")
  plot(fit)
  dev.off()
  saveRDS(fit,"opls.rds")
  write(data.frame(VIP=ropls::getVipVn(fit)),"vip.tsv")
} else {
  lines <- strsplit(readLines(args[3]),"\t",fixed=TRUE)
  sets <- setNames(lapply(lines,function(a) unique(a[-c(1,2)])),vapply(lines,function(a)a[1],character(1)))
  stopifnot(length(sets)>0,!anyDuplicated(names(sets)),all(lengths(sets)>0))
  if(mode=="gsea"){
    ranks <- mat(args[2])
    stopifnot(ncol(ranks)==1,all(is.finite(ranks)),any(ranks>0),any(ranks<0))
    if(native){
    res <- fgsea::fgseaMultilevel(sets,sort(setNames(ranks[,1],rownames(ranks)),decreasing=TRUE),minSize=10,maxSize=500)
    res$leadingEdge <- vapply(res$leadingEdge,paste,character(1),collapse=",")
    } else res <- permutation_gsea(setNames(ranks[,1],rownames(ranks)),sets)
    write.table(res,"gsea.tsv",quote=FALSE,sep="\t",row.names=FALSE)
  } else if(mode=="immune"){
    x <- mat(args[2])
    stopifnot(all(is.finite(x)))
    coverage <- vapply(sets,function(g)sum(g %in% rownames(x)),integer(1))
    write(data.frame(mapped=coverage,total=lengths(sets)),"coverage.tsv")
    if (!any(coverage>=5)) stop("Insufficient marker overlap")
    score <- if("ssgseaParam" %in% getNamespaceExports("GSVA")) {
      GSVA::gsva(GSVA::ssgseaParam(x,sets,minSize=5,maxSize=500),verbose=FALSE)
    } else GSVA::gsva(x,sets,method="ssgsea",min.sz=5,max.sz=500,parallel.sz=1,verbose=FALSE)
    write(score,"ssgsea.tsv")
    if(min(dim(score))>=2){
      pdf("immune.pdf")
      heatmap(score,scale="none")
      dev.off()
    }
  } else {
    genes <- unique(readLines(args[2]))
    bg <- unique(readLines(args[4]))
    stopifnot(length(genes)>0,all(genes %in% bg))
    res <- if(!native) ora_base(genes,bg,sets) else clusterProfiler::enricher(genes,universe=bg,TERM2GENE=stack(sets)[,2:1],pAdjustMethod="BH",pvalueCutoff=1,qvalueCutoff=1)
    if(is.null(res)) stop("No mapped enrichment results")
    write.table(as.data.frame(res),"ora.tsv",sep="\t",quote=FALSE,row.names=FALSE)
  }
}
capture.output(sessionInfo(),file="sessionInfo.txt")
