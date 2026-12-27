# Redraw both figures from the numerical tables only. Uses base R.
root <- "local-data/c169"
tab <- function(x) read.delim(file.path(root,paste0(x,".tsv")),quote="",comment.char="")
sc <- tab("scaffolds")
m <- subset(tab("transfer"),id=="all")
edges <- subset(tab("boundaries"),method=="audio")
pr <- tab("pr")
p <- tab("annotated-peaks")
a <- subset(p,method=="audio")
z <- tab("zepp-neighborhoods")
cand <- tab("candidates")
resid <- subset(cand,augustus_exons=="." & xeno_exons==".")
seed <- subset(cand,rank==843)
hits <- tab("matches-843")
band <- tab("band-843")
ext <- tab("extension-843")
draws <- tab("perturb-843")
seedSupport <- subset(ext,covered>=0.8*nrow(hits))
stopifnot(nrow(seed)==1,all(diff(seedSupport$offset0)==1))
ink <- "#142E43"
muted <- "#496477"
grid <- "#DFE7EC"
teal <- "#007B73"
orange <- "#C55220"
blue <- "#3454A4"
gray <- "#8C9DA9"
palette <- c(audio=teal,dna=orange,triplet=blue,composition=gray)
setup <- function(title,sub,footer) {
  par(mfrow=c(2,2),oma=c(2,1,5.1,1.5),mar=c(3.7,4.6,3.1,1.3),bty="n",
    mgp=c(2.25,.5,0),tcl=-.2,las=1,fg=ink,col=ink,col.axis=muted,col.lab=muted,
    cex=1,cex.axis=.88,cex.lab=.94,family="sans",xaxs="i",yaxs="i")
  function() {
    mtext(title,side=3,line=2.45,outer=TRUE,adj=.033,font=2,cex=1.6,col=ink)
    mtext(sub,side=3,line=.64,outer=TRUE,adj=.033,cex=1.02,col=muted)
    mtext(footer,side=1,line=.35,outer=TRUE,adj=.033,cex=.88,col=muted)
  }
}
panel <- function(title,sub) {
  mtext(title,3,1.48,adj=0,font=2,cex=1.11,col=ink)
  mtext(sub,3,.37,adj=0,cex=.87,col=muted)
}
frameplot <- function(x,y,xlab,ylab,ticks=pretty(y),xt=pretty(x)) {
  plot(0,0,type="n",xlim=x,ylim=y,axes=FALSE,xlab=xlab,ylab=ylab)
  abline(h=ticks,col=grid)
  axis(2,at=ticks,col=NA,col.ticks=NA)
  axis(1,at=xt,col=grid,col.ticks=gray)
}
overview <- function() {
  finish <- setup("What Genome Grid heard in a green alga",
    "Coccomyxa subellipsoidea C-169    /    48.83 Mb    /    29 scaffolds    /    Frozen human coding models and a separate periodicity scan",
    "GCF_000258705.1    |    RefSeq, UCSC Simple Repeats and RepeatMasker    |    Zepp neighborhoods inferred from exact sequence matches")
  frameplot(c(0,1),c(0,1),"Recall","Precision")
  panel("A    Recognizing coding sequence","Average precision at 1,525,614 centers. Dotted baseline is 0.257.")
  abline(h=m$prevalence[1],lty=3,lwd=1.8,col=muted)
  for(k in c("composition","triplet","dna","audio")){
    d <- subset(pr,method==k)
    lines(d$recall,d$precision,lwd=2.3,col=palette[k],lty=if(k=="dna") 2 else 1)
  }
  k <- c("dna","audio","triplet","composition")
  legend("bottomleft",legend=sprintf("%s   %.3f",c("DNA","Audio","Triplet","Base counts"),m$ap[match(k,m$method)]),
         bty="n",lty=c(2,1,1,1),lwd=2,col=palette[k],ncol=2,cex=.85)
  frameplot(c(-240,240),c(0,.45),"Distance from transition (bp)","Mean audio model score",seq(0,.4,.1),seq(-240,240,80))
  panel("B    What changes at a boundary?","Positive distances point into the annotated region")
  abline(v=0,lty=3,col=muted)
  for(k in c("CDS","transcript")){
    d <- subset(edges,type==k)
    lines(d$offset_bp,d$mean_score,col=if(k=="CDS") teal else blue,lwd=3,type="o",pch=16,cex=.65)
  }
  legend("topleft",c("CDS  (9,698 edges)","Transcript  (16,856)"),col=c(teal,blue),lwd=2,bty="n",cex=.86)
  frameplot(c(0,1000),c(0,100),"Number of audio peaks reviewed","Cumulative overlap (%)",seq(0,100,20))
  panel("C    All 100 top peaks overlap tandem repeats","A window can overlap multiple tracks")
  for(key in c("tandem","masker","Zepp","no_track")){
    lines(a$rank,100*cumsum(a[[key]])/a$rank,col=c(tandem=teal,masker=blue,Zepp=orange,no_track=gray)[key],lwd=2.4)
  }
  abline(v=100,col=muted,lty=3)
  legend("center",c("Tandem","RepeatMasker","Zepp match","Unassigned intergenic"),
         col=c(teal,blue,orange,gray),lwd=2.3,ncol=2,cex=.85,bty="n")
  frameplot(c(0,1000),c(0,nrow(z)+1),"Number of peaks reviewed","Zepp neighborhoods hit",c(0,5,10,15,20,26))
  panel("D    Both scans reach 25 of 26 Zepp regions","The first peak in a neighborhood counts once")
  for(k in c("audio","dna")){
    d <- subset(p,method==k)
    first <- vapply(seq_len(nrow(z)),function(i) min(c(Inf,d$rank[d$id==z$id[i] & d$start0<z$end0[i] & d$end0>z$start0[i]])),0)
    lines(0:1000,vapply(0:1000,function(j) sum(first<=j),0),type="s",lwd=2.6,col=palette[k],lty=if(k=="dna") 2 else 1)
  }
  legend("topleft",c("Audio","DNA"),col=c(teal,orange),lty=c(1,2),lwd=2.5,bty="n",cex=.88)
  finish()
}
detail <- function() {
  finish <- setup("A short sequence recurs across 22 scaffolds",
    "Audio rank 843    /    Scaffold 13    /    NW_005178030.1    /    1,582,176 to 1,582,432 bp (zero-based, end excluded)",
    "Exploratory follow-up    |    Local matches support a repeated sequence. Its family, origin and function are unresolved.")
  par(mar=c(3.7,4.6,3.1,1.3))
  frameplot(c(0,4.1),c(30,0),"Scaffold position (Mb)","Scaffold",c(1,5,10,15,20,25,29),0:4)
  panel("A    64 other sites share sequence","At least 50 bases per site are covered by exact 25-base matches")
  segments(0,1:29,sc$length/1e6,1:29,col="#B7C9D1",lwd=2)
  points(hits$hit_start0/1e6,match(hits$id,sc$id),pch=16,col=teal,cex=.78)
  points(seed$start0/1e6,match(seed$id,sc$id),pch=18,col=orange,cex=1.45)
  legend("bottomright",c("Original peak","Other matches"),col=c(orange,teal),pch=c(18,16),bty="n",cex=.88)
  frameplot(c(-100,500),c(0,68),"Offset from window start (bp)","Alignments covering base",seq(0,64,16))
  panel("B    Shared sequence extends past the window","Each base of a 128 bp stretch has at least 52 aligned sites")
  rect(0,0,256,67,col="#EDF2F6",border=NA)
  abline(v=c(0,256),col=gray,lty=3)
  lines(ext$offset0,ext$covered,col=teal,lwd=2.7)
  segments(min(seedSupport$offset0),4,max(seedSupport$offset0)+1,4,col=orange,lwd=4)
  text(8,59,"Scanned\nwindow",adj=0,col=muted,cex=.9)
  frameplot(c(.5,3.6),c(.5,3.6),"Direct DNA power relative to shuffles","Audio power relative to shuffles",seq(1,3,.5),seq(1,3,.5))
  panel("C    Direct DNA shows a similar signal","Power in bins 4 to 6 divided by the median of 199 pair shuffles")
  abline(v=1,h=1,col=gray,lty=3)
  abline(0,1,col=muted,lty=2)
  points(band$dna/band$dna_median,band$audio/band$audio_median,pch=21,cex=1.1,bg=teal,col="white")
  legend("topleft",c("64 other sites","Equal enrichment"),pch=c(16,NA),lty=c(NA,2),col=c(teal,muted),bty="n",cex=.85)
  frameplot(c(.5,3.5),c(0,.20),"","Power fraction in bins 4 to 6",seq(0,.2,.05),numeric())
  panel("D    Shuffling the neighboring bases weakens the peak","500 shuffles per part, keeping the other bases fixed")
  parts <- list(draws$seed_band[draws$part=="shared"],draws$seed_band[draws$part=="remainder"])
  boxplot(parts,at=c(2,3),add=TRUE,axes=FALSE,boxwex=.45,col=c("#C1E3DD","#D4DCEE"),border=ink,outpch=16,outcex=.45)
  points(1,seed$share,pch=18,cex=1.6,col=orange)
  axis(1,at=1:3,labels=c("Original","Shared part shuffled","Rest shuffled"),tick=FALSE,cex.axis=.85)
  text(1,seed$share+.017,sprintf("%.3f",seed$share),col=orange,font=2)
  finish()
}
for(name in c("overview","detail")) {
  file <- if(name=="overview") "c169-scan.png" else "c169-repeat.png"
  png(file.path(root,file),width=2160,height=1512,res=150,pointsize=12,bg="white")
  get(name)()
  invisible(dev.off())
}
pdf(file.path(root,"c169-figures.pdf"),width=14.4,height=10.08,pointsize=12,useDingbats=FALSE)
overview()
detail()
invisible(dev.off())
