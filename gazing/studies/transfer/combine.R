# Exploratory incremental-feature test using the same split.
setwd("local-data/transfer")
l <- read.delim("layout.tsv")
n <- sum(l$n)
y <- bitwAnd(readBin("labels.u8","integer",n=n,size=1,signed=FALSE),1)
tag <- rep(l$split,l$n)
train <- which(tag=="train")
stopifnot(identical(train,seq_along(train)))
readX <- function(f,n)matrix(readBin(f,"double",n=n*19,endian="little"),nrow=19)[1:15,,drop=FALSE]
ap <- function(y,s){
  o <- order(-s,method="radix")
  k <- which(!duplicated(s[o],fromLast=TRUE))
  t <- cumsum(y[o])[k]
  sum((t/k)*diff(c(0,t/sum(y))))
}
res <- list()
for(pair in list(c("dna","a75"),c("a28","a75"),c("dna","a28"))){
  con <- lapply(pair,function(m)file(paste0(m,".bin"),"rb"))
  nextX <- function(n)cbind(1,t(readX(con[[1]],n)),t(readX(con[[2]],n)))
  fit <- glm.fit(nextX(length(train)),y[train],family=binomial())
  stopifnot(fit$converged,fit$rank==31)
  pred <- numeric(n)
  for(i in seq(length(train)+1,n,50000)){
    j <- i:min(n,i+49999)
    pred[j] <- plogis(drop(nextX(length(j)) %*% fit$coefficients))
  }
  lapply(con,close)
  for(t in c("test","alga")){
    for(id in c("all",l$id[l$split==t])){
      j <- tag==t
      if(id!="all")j <- j & rep(l$id,l$n)==id
      res[[length(res)+1]] <- data.frame(task=if(t=="test")"humanCDS" else "algaCDS",id=id,method=paste(pair,collapse="+"),AP=ap(y[j],pred[j]))
    }
  }
}
d <- do.call(rbind,res)
write.table(d,"combined.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(d[d$id=="all",])
