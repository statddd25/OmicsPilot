# Offline, transparent alternatives when fgsea/clusterProfiler are not installed.
# Input ranked genes must be unique and finite. Two-sided BH uses sign-specific nulls.
permutation_gsea <- function(ranks, sets, nperm=1000L){
  ranks <- sort(ranks,decreasing=TRUE)
  n <- length(ranks)
  stopifnot(!anyDuplicated(names(ranks)),all(is.finite(ranks)),min(ranks)<0,max(ranks)>0)
  sets <- lapply(sets,intersect,y=names(ranks))
  sets <- sets[lengths(sets)>=10 & lengths(sets)<=500 & lengths(sets)<n]
  if(!length(sets)) stop("No gene sets with adequate overlap")
  if(length(unique(lengths(sets)))>250L) stop("Use a smaller GMT or fgsea for many distinct set sizes")
  null <- new.env(parent=emptyenv())
  score <- function(i,detail=FALSE){
    i <- sort.int(i)
    w <- abs(ranks[i])
    if(sum(w)==0) w[] <- 1
    cum <- cumsum(w)/sum(w)
    misses <- (i-seq_along(i))/(n-length(i))
    up <- cum-misses
    down <- c(0,head(cum,-1))-misses
    pos <- max(up)>=-min(down)
    es <- if(pos) max(up) else min(down)
    if(!detail) return(es)
    core <- if(pos) i[seq_len(which.max(up))] else i[which.min(down):length(i)]
    list(es=es,core=paste(names(ranks)[core],collapse=","))
  }
  ans <- do.call(rbind,lapply(names(sets),function(term){
    idx <- match(sets[[term]],names(ranks))
    k <- length(idx)
    key <- as.character(k)
    if(is.null(null[[key]])) null[[key]] <- replicate(nperm,score(sample.int(n,k)))
    obs <- score(idx,TRUE)
    dist <- null[[key]]
    same <- dist[sign(dist)==sign(obs$es)]
    if(!length(same)) stop("Degenerate null distribution")
    data.frame(pathway=term,size=k,ES=obs$es,NES=obs$es/mean(abs(same)),
      pval=(1+sum(abs(same)>=abs(obs$es)))/(1+length(same)),leadingEdge=obs$core)
  }))
  ans$padj <- p.adjust(ans$pval,"BH")
  ans[order(ans$padj),]
}
ora_base <- function(genes,bg,sets){
  bg <- intersect(bg,unique(unlist(sets,use.names=FALSE)))
  genes <- intersect(bg,genes)
  sets <- lapply(sets,intersect,y=bg)
  sets <- sets[lengths(sets)>=10 & lengths(sets)<=500]
  if(!length(sets)||!length(genes)) stop("Insufficient annotated overlap")
  hits <- lapply(sets,intersect,y=genes)
  p <- phyper(lengths(hits)-1,lengths(sets),length(bg)-lengths(sets),length(genes),lower.tail=FALSE)
  d <- data.frame(term=names(sets),background=length(bg),mapped_query=length(genes),
    size=lengths(sets),k=lengths(hits),genes=vapply(hits,paste,character(1),collapse=","),
    p=p,FDR=p.adjust(p,"BH"))
  d[order(p),]
}
