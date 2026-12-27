# Annotation only enters after ranking. Genomic coordinates are 0-based, half-open.
options(warn=2)
root <- "local-data/c169"
path <- function(x) file.path(root,x)
loadtab <- function(x) read.delim(path(paste0(x,".tsv")),quote="",comment.char="")
save <- function(x,name) write.table(x,path(paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
p <- loadtab("blind-peaks")
sc <- loadtab("scaffolds")
t <- loadtab("tracks")
w <- read.delim(gzfile(path("windows.tsv.gz")),colClasses=c("character",rep("numeric",11)),quote="",comment.char="")
# Disjoint coordinate ranges simplify vectorized interval queries.
sc$offset <- cumsum(c(0,head(sc$length,-1)+1e5))
offset <- function(ids) sc$offset[match(ids,sc$id)]
t$a <- t$start0+offset(t$id)
t$b <- t$end0+offset(t$id)
w$a <- w$start0+offset(w$id)
p$a <- p$start0+offset(p$id)
stopifnot(!anyNA(t$a), !anyNA(w$a), !anyNA(p$a))
index <- function(a,b) list(a=sort(a),b=sort(b))
hits <- function(x,a,b) findInterval(b-1,x$a)>findInterval(a,x$b)
idx <- lapply(split(t,t$track),function(df) index(df$a,df$b))
# Merge overlapping hits from two Zepp references and group nearby blocks.
# Require >=500 distinct supported bases per neighborhood, allowing gaps <=5 kb.
z <- t[t$track=="Zepp",]
z <- z[order(z$a),]
group <- function(a,b,gap) cumsum(c(TRUE,tail(a,-1)>head(cummax(b),-1)+gap))
reduce <- function(d, gap) {
  d$group <- group(d$a,d$b,gap)
  data.frame(a=d$a[!duplicated(d$group)],b=cummax(d$b)[!duplicated(d$group,fromLast=TRUE)],
             bp=as.numeric(rowsum(d$b-d$a,d$group)))
}
segments <- reduce(z,0)
clusters <- subset(reduce(segments,5000),bp>=500)
s <- findInterval(clusters$a,sc$offset)
save(data.frame(id=sc$id[s],start0=clusters$a-sc$offset[s],end0=clusters$b-sc$offset[s],supported_bp=clusters$bp),"zepp-neighborhoods")
idx$Zepp_near <- index(clusters$a,clusters$b)
label <- function(a,b) {
  m <- as.data.frame(lapply(idx,hits,a=a,b=b))
  m$masker <- m$Simple_repeat|m$Low_complexity|m$rRNA
  m$organelle <- m$mitochondrion|m$plastid
  m$explained <- m$masker|m$tandem|m$Zepp|m$organelle
  m$no_track <- !m$explained & !m$transcript & !m$Zepp_near
  m
}
j <- match(p$a*1e4+p$width,w$a*1e4+w$width)
stopifnot(!anyNA(j))
p$gc <- w$gc_count[j]/p$width
p$other_share <- ifelse(p$method=="audio",w$dna_share[j],w$audio_share[j])
p$s <- match(p$id,sc$id)
p$end_gap <- pmin(p$start0,sc$length[p$s]-p$end0)
annot <- label(p$a,p$a+p$width)
p <- cbind(p,annot)
tx <- t[t$track=="transcript",]
p$gene_ids <- vapply(seq_len(nrow(p)),function(i) {
  if(!p$transcript[i]) return(".")
  k <- tx$a<p$a[i]+p$width[i]&tx$b>p$a[i]
  paste(unique(tx$label[k]),collapse=",")
},"")
p$context <- ifelse(p$CDS,"CDS",ifelse(p$exon,"other_exon",ifelse(p$intron,"intron","intergenic")))
stopifnot(all((p$gene_ids!=".")==p$transcript))
save(p[,names(p)!="a"],"annotated-peaks")

# Control the scan's review budget for scaffold, width and GC. No conditioning
# on annotation. Report failures to match, including unusual GC at scaffold ends.
set.seed(169)
pool <- split(seq_len(nrow(w)),paste(w$id,w$width))
gc <- w$gc_count/w$width
draws <- 200L
matched <- lapply(which(p$rank<=100),function(i) {
  k <- pool[[paste(p$id[i],p$width[i])]]
  k <- k[abs(gc[k]-p$gc[i])<=0.02 & abs(w$start0[k]-p$start0[i])>=p$width[i]+1000]
  if (!length(k)) return(NULL)
  data.frame(i,draw=seq_len(draws),row=k[sample.int(length(k),draws,replace=TRUE)],available=length(k))
})
m <- do.call(rbind,matched)
a <- w$a[m$row]
m <- cbind(m,method=p$method[m$i],rank=p$rank[m$i],id=w$id[m$row],start0=w$start0[m$row],
           width=w$width[m$row],gc=gc[m$row],label(a,a+w$width[m$row]))
save(m[,!names(m)%in%c("row","i")],"matched")
results <- list()
for (meth in c("audio","dna")) for (key in names(annot)) {
  k <- m$method==meth
  n <- unique(m$i[k])
  drawsums <- as.numeric(rowsum(as.integer(m[[key]][k]),m$draw[k]))
  results[[paste(meth,key)]] <- data.frame(method=meth,track=key,
    top100=sum(p[[key]][p$method==meth & p$rank<=100]),matched_n=length(n),
    matched_hits=sum(p[[key]][n]),expected=mean(drawsums),
    q025=quantile(drawsums,0.025,type=1),q975=quantile(drawsums,0.975,type=1),
    top1000=sum(p[[key]][p$method==meth]))
}
bench <- do.call(rbind,results)
save(bench,"recovery")
print(bench[bench$method=="audio",])
print(with(subset(p,method=="audio"),table(context,explained)))
shared <- lapply(c(100,1000),function(n) {
  aa <- subset(p,method=="audio"&rank<=n)
  dd <- subset(p,method=="dna"&rank<=n)
  data.frame(budget=n,audio_touch_dna=sum(hits(index(dd$a,dd$a+dd$width),aa$a,aa$a+aa$width)),
    dna_touch_audio=sum(hits(index(aa$a,aa$a+aa$width),dd$a,dd$a+dd$width)))
})
save(do.call(rbind,shared),"concordance")

# Transfer test for the original frozen human predictors at 256-base centers.
v <- w[w$width==256,]
center <- v$a+128
y <- hits(idx$CDS,center,center+1)
genes <- hits(idx$transcript,center,center+1)
models <- c("composition","triplet","dna","audio")
metrics <- curves <- list()
for(method in models) {
  score <- v[[paste0(method,"_cds")]]
  for (id in c("all",sc$id)) {
    k <- if(id=="all") seq_along(y) else which(v$id==id)
    o <- k[order(-score[k],method="radix")]
    last <- which(!duplicated(score[o],fromLast=TRUE))
    tp <- cumsum(y[o])[last]
    precision <- tp/last
    recall <- tp/sum(y[o])
    ap <- sum(precision*diff(c(0,recall)))
    metrics[[paste(method,id)]] <- data.frame(method,id,centers=length(k),cds=sum(y[k]),prevalence=mean(y[k]),ap)
    if(id=="all") {
      u <- unique(round(seq(1,length(last),length.out=1001)))
      curves[[method]] <- data.frame(method,precision=precision[u],recall=recall[u])
    }
  }
}
metrics <- do.call(rbind,metrics)
print(subset(metrics,id=="all"))
save(metrics,"transfer")
save(do.call(rbind,curves),"pr")
# Align observed positive/negative runs on the transition between centers.
# Require 8 centers on each side with no label flip, and no scaffold joins.
boundary <- function(truth,type) {
  runs <- rle(truth)
  i <- which(head(runs$lengths,-1)>=8 & tail(runs$lengths,-1)>=8)
  edge <- cumsum(runs$lengths)[i]
  edge <- edge[v$id[edge-7]==v$id[edge+8]]
  sign <- ifelse(truth[edge],-1,1)
  shifts <- seq(-240,240,32)
  loc <- outer(sign,shifts/32)+edge+0.5
  do.call(rbind,lapply(models,function(method) {
    signal <- matrix(v[[paste0(method,"_cds")]][loc],nrow=length(edge))
    data.frame(type,method,edges=length(edge),offset_bp=shifts,mean_score=colMeans(signal),
               fraction_higher_inside=mean(signal[,16]>signal[,1]))
  }))
}
save(rbind(boundary(y,"CDS"),boundary(genes,"transcript")),"boundaries")
stopifnot(nrow(p)==2000,all(p$transcript==(p$intron|p$exon)),all(!p$CDS|p$exon))
