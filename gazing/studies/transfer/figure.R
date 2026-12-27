# Run from the repository or replay directory after the benchmark.
d <- "local-data/transfer/"
e <- if(dir.exists("earlier")) "earlier/" else "local-data/echo/"
old <- do.call(rbind,lapply(c("genome","audit_genome","extra_genome"),function(s)read.delim(paste0(e,s,".tsv"))))
eHits <- old$hits[match(c("dna_graph_22","dry_graph22","audio_graph_22","feedback55_graph22","feedback75_graph22","feedback85_graph22"),old$method)]
metrics <- read.delim(paste0(d,"metrics.tsv"))
arrays <- read.delim(paste0(d,"arrays.tsv"))
orderedVals <- function(df,k)df[[k]][match(c("dna","a0","a28","a55","a75","a85"),df$method)]
sHits <- orderedVals(subset(arrays,score=="graph22" & budget==10),"hits")
tAP <- orderedVals(subset(metrics,task=="tandem" & score=="peak"),"AP")
cAP <- orderedVals(subset(metrics,task=="humanCDS" & score=="refit"),"AP")
ink="#132F40"; muted="#455F6E"; green="#007568";rust="#AB481D";pale="#F3F6F5";line="#DDE5E6"
png(paste0(d,"transfer-results.png"),width=1840,height=1260,res=72,pointsize=20,bg=pale,
    type=if(Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
plot.new();plot.window(xlim=c(0,1840),ylim=c(1260,0))
say <- function(x,y,s,size=24,col=ink,b=FALSE,a=0)text(x,y,s,cex=size/20,col=col,font=if(b)2 else 1,adj=c(a,.5))
say(62,48,"DNA MATRIX     /     TRANSFER TESTS                                         18 DEC 2026",21,green,TRUE)
say(60,111,"The strongest echo helps one detector and hurts others",53,ink,TRUE)
say(62,167,"Horizontal axis shows audio feedback. Higher scores are better within each panel. The dashed line shows direct DNA.",28,muted)
card <- function(x,y,title,sub,v,hi,col,fmt){
  rect(x,y,x+846,y+445,col="white",border=line)
  say(x+34,y+45,title,33,ink,TRUE)
  say(x+34,y+91,sub,23,muted)
  px <- function(i)x+100+i*(681/85)
  py <- function(i)y+368-211*i/hi
  for(h in c(0,hi/2,hi)){
    segments(x+81,py(h),x+805,py(h),col=line,lwd=1.75)
    say(x+68,py(h),if(hi>=1)h else sprintf("%.2f",h),20,muted,FALSE,1)
  }
  segments(x+81,py(v[1]),x+805,py(v[1]),col="#72848D",lwd=2,lty="44")
  z <- c(0,28,55,75,85)
  xx <- px(z);yy <- py(v[-1])
  lines(xx,yy,col=col,lwd=5)
  points(xx,yy,pch=21,col="white",lwd=2.5,bg=col,cex=1.25)
  for(i in 1:5){
    say(xx[i],yy[i]-28,sprintf(fmt,v[i+1]),24,col,TRUE,.5)
    say(xx[i],y+405,paste0(z[i],"%"),24,ink,i %in% c(2,4),.5)
  }
}
card(60,213,"Epistylis arrays","Distinct candidates in 100 calls   /   22-base graph score",eHits,100,green,"%d")
card(934,213,"Spyradenecus arrays","Distinct candidates in 10 calls   /   22-base graph score",sHits,10,rust,"%d")
card(60,685,"Algal tandem repeats","Average precision   /   Broad Fourier peak",tAP,0.3,rust,"%.3f")
card(934,685,"Human coding regions","Average precision   /   Classifier refit for each input",cAP,0.5,rust,"%.3f")
say(62,1180,"Array hits allow 128 bases on either side of a candidate. Epistylis was used to develop the detector.",24,muted)
say(62,1220,"Coding scores use four held-out human regions. Repeat scores use all 29 C-169 scaffolds. Windows overlap.",24,muted)
invisible(dev.off())
