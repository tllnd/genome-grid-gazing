# Exploratory check against repeated counting of overlapping windows.
d <- "local-data/transfer/"
l <- read.delim(paste0(d,"layout.tsv"))
tr <- subset(read.delim("local-data/c169/tracks.tsv",quote="",comment.char="",colClasses="character"),track=="tandem")
tr$start0 <- as.integer(tr$start0)
tr$end0 <- as.integer(tr$end0)
labels <- split(seq_len(nrow(tr)),tr$id)
n <- sum(l$n)
alga <- which(rep(l$split,l$n)=="alga")
contig <- rep(seq_len(nrow(l)),l$n)
local <- sequence(l$n)-1L
results <- list()
for(m in c("dna","a0","a28","a55","a75","a85")){
  s <- matrix(readBin(paste0(d,m,".bin"),"double",n=n*19,endian="little"),nrow=19)[19,]
  path <- alga[order(-as.numeric(s[alga]),method="radix")]
  taken <- logical(n)
  ids <- integer(500)
  j <- 0
  for(i in path){
    if(taken[i])next
    j <- j+1
    ids[j] <- i
    # Centers at 32-base strides, keep intervals at least 1 kb apart.
    taken[i+seq(-min(39,local[i]),min(39,l$n[contig[i]]-1-local[i]))] <- TRUE
    if(j==length(ids))break
  }
  stopifnot(j==500)
  for(pad in c(0,128)){
    used <- logical(nrow(tr))
    other <- logical(nrow(tr))
    for(h in seq_along(ids)){
      i <- ids[h]
      p <- local[i]*32+128
      z <- labels[[l$id[contig[i]]]]
      v <- z[!used[z] & tr$start0[z]-pad<=p & tr$end0[z]+pad>p]
      if(length(v)){
        a <- tr$start0[v]
        b <- tr$end0[v]
        win <- v[order(pmax(0,a-p,p-b+1),abs(a+b-1-2*p),v)[1]]
        used[win] <- TRUE
        if(!(tr$label[win] %in% c(21:23,42:44)))other[win] <- TRUE
      }
      if(h %in% c(100,500))results[[length(results)+1]] <- data.frame(method=m,budget=h,padding=pad,hits=sum(used),otherPeriod=sum(other))
    }
  }
}
x <- do.call(rbind,results)
write.table(x,paste0(d,"regions.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(x)
