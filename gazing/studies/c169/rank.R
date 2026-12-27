# Fix genomic calls from one signal at a time before opening annotation files.
root <- "local-data/c169"
path <- function(x) file.path(root,x)
w <- read.delim(gzfile(path("windows.tsv.gz")), colClasses=c("character",rep("numeric",11)),quote="",comment.char="")
sc <- read.delim(path("scaffolds.tsv"))
w$s <- match(w$id,sc$id)
w$end0 <- w$start0+w$width
stopifnot(!anyNA(w$s),all(w$end0<=sc$length[w$s]),all(w$start0>=0),
          all(is.finite(w$audio_share)),all(is.finite(w$dna_share)))
sizes <- c(256,1024,4096)
counts <- floor(outer(sc$length,sizes,"-") / rep(c(32,256,1024),each=nrow(sc)))+1
stopifnot(all(table(w$s,w$width)==counts))
calls <- function(method, budget=1000L) {
  score <- w[[paste0(method,"_share")]]
  bins <- w[[paste0(method,"_bin")]]
  tail <- numeric(nrow(w))
  for (n in sizes) {
    j <- which(w$width==n)
    tail[j] <- rank(-score[j],ties.method="max")/length(j)
  }
  # Equalize window scales by empirical tail fraction. Greedily retain
  # the stronger interval when two overlap or are less than 1 kb apart.
  selected <- integer(budget)
  used <- lapply(sc$length,function(n) raw(n))
  i <- 0L
  for(j in order(tail, w$width,w$s,w$start0,method="radix")) {
    s <- w$s[j]
    a <- w$start0[j]
    b <- w$end0[j]
    if(any(used[[s]][(a+1):b]!=as.raw(0))) next
    used[[s]][max(1,a-999):min(sc$length[s],b+1000)] <- as.raw(1)
    i <- i+1L
    selected[i] <- j
    if(i==budget) break
  }
  stopifnot(i==budget)
  j <- selected
  data.frame(method,rank=seq_len(i),id=w$id[j],start0=w$start0[j],end0=w$end0[j],
             width=w$width[j],share=score[j],bin=bins[j],period_bp=w$width[j]/bins[j],tail_fraction=tail[j])
}
p <- rbind(calls("audio"),calls("dna"))
write.table(p,path("blind-peaks.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(table(p$method[p$rank<=100],p$width[p$rank<=100]))
