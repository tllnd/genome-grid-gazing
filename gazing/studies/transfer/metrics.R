# Retrospective tests, run from the dna-matrix root after coding.mjs
setwd("local-data/transfer")
layout <- read.delim("layout.tsv")
n <- sum(layout$n)
tag <- rep(layout$split,layout$n)
train <- which(tag=="train")
test <- which(tag=="test")
alga <- which(tag=="alga")
mask <- readBin("labels.u8","integer",n=n,size=1,signed=FALSE)
cds <- bitwAnd(mask,1)
tr <- as.integer(bitwAnd(mask,2)>0)
outside <- alga[bitwAnd(mask[alga],4)==0]
stopifnot(length(mask)==n,length(test)==131044,sum(cds[test])==4162,
          length(alga)==1525614,sum(cds[alga])==391516)
ap <- function(y,s) {
  o <- order(-s,method="radix")
  k <- which(!duplicated(s[o],fromLast=TRUE))
  t <- cumsum(y[o])[k]
  sum((t/k)*diff(c(0,t/sum(y))))
}
summaryRows <- pieces <- fits <- list()
pos <- cumsum(layout$n)
for (m in c("dna","a28","a55","a75","a85","a0")) {
  file <- paste0(m,".bin")
  stopifnot(file.size(file)==n*19*8)
  raw <- matrix(readBin(file,"double",n=n*19,endian="little"),nrow=19)
  stopifnot(all(is.finite(raw)))
  # Pre-existing features and training regions only, with separate coefficients.
  fit <- glm.fit(cbind(1,t(raw[1:15,train])),cds[train],family=binomial())
  stopifnot(fit$converged,fit$rank==16)
  w <- as.numeric(fit$coefficients)
  fits[[m]] <- data.frame(method=m,term=c("intercept","mean1","mean2","mean3","third","fourth","half","peak","entropy",paste0("band",0:6)),coefficient=w)
  score <- matrix(0,n,5,dimnames=list(NULL,c("frozen","refit","graph22","graph3","peak")))
  score[,c(1,3,4,5)] <- t(raw[16:19,])
  for(i in seq(1,n,by=50000)){
    j <- i:min(n,i+49999)
    score[j,2] <- plogis(w[1]+as.numeric(crossprod(w[-1],raw[1:15,j])))
  }
  rm(raw,fit)
  invisible(gc())
  row <- function(j,y,task,id,k) {
    pred <- score[j,k]
    o <- order(-pred,method="radix")
    # Boundary ties at top 1% receive their expected share.
    h <- ceiling(length(j)/100)
    cut <- pred[o[h]]
    p <- (sum(y[j][pred>cut])+(h-sum(pred>cut))*mean(y[j][pred==cut]))/h
    data.frame(task=task,id=id,method=m,score=k,n=length(j),positive=sum(y[j]),
               prevalence=mean(y[j]),AP=ap(y[j],pred),P_at_1pct=p)
  }
  for(task in c("humanCDS","algaCDS","tandem","otherTandem")){
    j <- switch(task,humanCDS=test,algaCDS=alga,tandem=alga,otherTandem=outside)
    isCDS <- grepl("CDS",task)
    y <- if(isCDS)cds else tr
    for(k in if(isCDS)c("frozen","refit","graph22","graph3") else c("graph22","peak")) {
      r <- row(j,y,task,"all",k)
      if(m %in% c("dna","a28") && k %in% c("frozen","refit")){
        expected <- if(task=="humanCDS")c(dna=.408424298506138,a28=.406175633026296) else c(dna=.648811867855807,a28=.641205917747585)
        if(abs(r$AP-expected[m])>1e-6){print(r);stop("baseline mismatch")}
      }
      summaryRows[[length(summaryRows)+1]] <- r
      for(i in which(layout$split==tag[j[1]])){
        idx <- (pos[i]-layout$n[i]+1):pos[i]
        if(task=="otherTandem")idx <- idx[bitwAnd(mask[idx],4)==0]
        if(sum(y[idx])>0)pieces[[length(pieces)+1]] <- row(idx,y,task,layout$id[i],k)
      }
    }
  }
  print(tail(do.call(rbind,summaryRows),12))
  rm(score)
  invisible(gc())
}
saveTsv <- function(x,file)write.table(do.call(rbind,x),file,sep="\t",quote=FALSE,row.names=FALSE)
saveTsv(summaryRows,"metrics.tsv")
saveTsv(pieces,"per-record.tsv")
saveTsv(fits,"refits.tsv")
