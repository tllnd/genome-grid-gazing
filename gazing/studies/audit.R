# Draw after audit.mjs. The same ranks should give the same model scores
# in the saved run table and all three sets of controls.
args <- commandArgs(TRUE)
out <- file.path(if(length(args)) args[1] else "local-data/fourier","audit")
d <- read.delim(file.path(out,"controls.tsv"))
overlap <- read.delim(file.path(out,"overlaps.tsv"))
ranks <- sort(unique(d$rank))
stopifnot(all(d$draws==1000), all(table(d$rank,d$mode)==1),
          all(abs(d$original-overlap$score[d$rank])<1e-10))
loc <- overlap[ranks,]
name <- ifelse(loc$touchesGene==0,"Intergenic",loc$genes)
name <- sub("ENSG00000227757,","",name)
name[nchar(name)>25] <- "Two gene spans"
type <- ifelse(loc$touchesCDS==1,"CDS","No CDS")
labs <- paste0(loc$chr,"   ",format(loc$peak0+1,big.mark=",",trim=TRUE))
inks <- c(bases="#839AAC",pairs="#C06023",phase="#007C76")
ink <- "#142F43"
plot_audit <- function() {
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend=1,family="Helvetica",bg="white")
  plot.new()
  plot.window(c(0,1100),c(775,0))
  label <- function(x,y,s,size=1,col=ink,bold=FALSE,align=0)
    text(x,y,s,adj=c(align,0.5),col=col,font=if(bold) 2 else 1,cex=size)
  label(40,34,"GENOME GRID    /    HUMAN FOURIER PILOT                                        GENCODE 49    /    hg38",0.93,inks[3],TRUE)
  label(40,78,"Which sequence patterns keep the coding score high?",1.95,ink,TRUE)
  label(40,114,"Each control reshuffles a 256-base window 1,000 times. Dots mark medians and lines span the 5th to 95th percentiles.",1)
  label(40,153,"Preserve",1,ink,TRUE)
  label(125,153,"Base counts",1,inks[1],TRUE)
  label(281,153,"Dinucleotide counts",1,inks[2],TRUE)
  label(494,153,"Base counts at each triplet position",1,inks[3],TRUE)
  points(886,153,pch=18,col=ink,cex=1.4)
  label(902,153,"Original score",1,ink,TRUE)
  px <- function(x) 386+663*x
  for (x in seq(0,1,0.2)) {
    segments(px(x),205,px(x),686,col="#D5DFE6")
    label(px(x),189,sprintf("%.1f",x),0.93,ink,FALSE,0.5)
  }
  label(40,189,"Peak and position",0.93)
  label(270,189,"Run overlap",0.93)
  for(i in seq_along(ranks)) {
    y <- 231+53.5*(i-1)
    label(40,y-8,name[i],1,ink,TRUE)
    label(40,y+10,labs[i],0.86,"#496476")
    label(270,y,type[i],0.95,if(type[i]=="CDS")inks[3] else ink)
    for(j in 1:3) {
      f <- d[d$rank==ranks[i] & d$mode==names(inks)[j],]
      a <- y+(j-2)*11
      segments(px(f$q05),a,px(f$q95),a,col=inks[j],lwd=2)
      points(px(f$median),a,col=inks[j],pch=16,cex=0.89)
    }
    points(px(loc$score[i]),y,pch=18,col=ink,cex=1.35)
    segments(40,y+26.5,1050,y+26.5,col="#D5DFE6")
  }
  label(40,715,"We selected the top peak per test chromosome, the five highest runs outside CDS and the top intergenic run. One peak qualified twice.",0.93)
  label(40,742,"Positions are 1-based. Triplet positions start at the window edge and imply no reading frame. These scores do not establish translation.",0.93)
}
png(file.path(out,"shuffle-audit.png"),width=11,height=7.75,units="in",res=160,pointsize=10)
plot_audit()
invisible(dev.off())
