# Base R figure. All axes and labels are derived from the exported tables.
root <- "local-data/c169/identity"
tab <- function(s) read.delim(file.path(root,paste0(s,".tsv")),stringsAsFactors=FALSE,quote="")
ink <- "#122D42"; grey <- "#475F70"; teal <- "#097E79"; light <- "#D7E9E5"; rust <- "#C4512E"; blue <- "#406A93"
base <- function() {
  par(mar=rep(0,4),xaxs="i",yaxs="i",fg=ink,family="sans")
  plot.new(); plot.window(c(0,100),c(0,72))
}
txt <- function(x,y,label,cex=1,col=ink,b=1,h=0) text(x,y,label,cex=cex,col=col,font=b,adj=c(h,.5))
bar <- function(x,y,x1,y1,col) rect(x,y,x1,y1,col=col,border=NA)
draw <- function() {
  base()
  txt(4,68.2,"Two different kinds of repeat in Coccomyxa",1.95,ink,2)
  txt(4,64.9,"C-169   /   Genome Grid audio screen     •     Candidate numbers refer to the original rank among 1,000 peaks.",1.02,grey)
  segments(4,62.5,96,62.5,col="#B9CBD3")
  txt(4,59.6,"843   /   The 128-base core matches eight published clones",1.27,ink,2)
  z <- subset(tab("clone-comparison"),region=="core")
  z <- z[order(-z$identity),]
  txt(4,56.7,"Clone",.83,grey,2);txt(11.9,56.7,"Accession",.83,grey,2)
  txt(22,56.7,"Matches",.83,grey,2)
  txt(32.5,56.7,"1",.82,grey,1,.5);txt(46,56.7,"64",.82,grey,1,.5);txt(59.6,56.7,"128",.82,grey,1,.5)
  txt(66.7,56.7,"Identity",.83,grey,2,1)
  for(i in seq_len(nrow(z))) {
    y <- 56.3-2.15*i; r <- z[i,]
    txt(4,y,r$clone,.91,ink,2)
    txt(11.9,y,r$accession,.86,grey)
    txt(28.8,y,paste0(r$matches," / ",r$columns),.87,grey,1,1)
    x <- strsplit(r$q_aligned,"")[[1]]; v <- strsplit(r$t_aligned,"")[[1]]
    xx <- 32.5+(r$q0+cumsum(x!="-")-1)*27.1/127
    bar(32.4,y-.7,59.71,y+.7,"#E7EEF0")
    take <- x!="-"; bar(xx[take]-.11,y-.7,xx[take]+.11,y+.7,ifelse(x[take]==v[take],teal,rust))
    if(any(!take)) points(xx[!take]+.10,rep(y+.83,sum(!take)),pch=25,bg=ink,col=ink,cex=.46)
    txt(66.7,y,sprintf("%.1f%%",100*r$identity),.95,ink,2,1)
  }
  for(j in 1:3){
    left <- c(4,14,33)[j];bar(left,35.65,left+1,36.65,c(teal,rust,"#E7EEF0")[j])
    txt(left+1.5,36.15,c("Match","Mismatch or deletion","Unaligned")[j],.84,grey)
  }
  points(45.3,36.2,pch=25,col=ink,bg=ink,cex=.7);txt(46.3,36.15,"Insertion in clone",.84,grey)
  a <- subset(tab("family-counts"),assembly=="C169")
  txt(71,56.7,"Matching intervals in C-169",.93,grey,2)
  for(i in 1:3){
    y <- 54-5.35*(i-1);col <- if(i==2) teal else blue
    txt(71,y,sprintf("%d bp at %d%%",a$min_span[i],round(a$min_identity[i]*100)),.9,grey)
    txt(96,y,format(a$intervals[i],big.mark=","),1.12,col,2,1)
    bar(71,y-2.8,96,y-1.25,"#E7EEF0");bar(71,y-2.8,71+25*a$intervals[i]/max(a$intervals),y-1.25,col)
  }
  txt(71,38.2,"Counts include partial matches.",.85,grey)
  txt(71,36.15,"The middle cutoff retains all 64 prior hits.",.85,grey)
  segments(4,33.7,96,33.7,col="#B9CBD3")
  txt(4,30.8,"924   /   An unclassified short repeat recurs in introns",1.27,ink,2)
  m <- tab("introns-924"); h <- tab("intron-controls-924")
  plot1 <- function(x,y,label,vals,obs,n) {
    txt(x,y,label,.96,ink,2)
    txt(x+40,y,sprintf("%d / %d",obs,n),1.1,rust,2,1)
    counts <- tabulate(vals+1,nbins=n+1)/length(vals)
    mid <- x+1.5+37*(0:n)/n
    for(q in c(.1,.2,.3)){
      segments(x,y-13.5+q*34,x+40,y-13.5+q*34,col="#E1E8EC")
      txt(x+40.3,y-13.5+q*34,paste0(round(q*100),"%"),.72,grey)
    }
    bar(mid-1,y-13.5,mid+1,y-13.5+34*counts,blue)
    segments(x,y-13.5,x+40,y-13.5,col="#B5C7CF")
    segments(mid[obs+1],y-13.5,mid[obs+1],y-3.2,col=rust,lwd=2)
    points(mid[obs+1],y-3.2,pch=19,col=rust,cex=.93)
    txt(mid,rep(y-15,n+1),0:n,.8,grey,1,.5)
    txt(x+20,y-17.1,"Intervals entirely within introns",.89,grey,1,.5)
  }
  plot1(4,27.3,"All C-169 sites",h$pooled_nonexon,sum(m$intron!="."),nrow(m))
  z <- subset(m,!start0 %in% c(206495,2675872))
  plot1(52.5,27.3,"Excluding the seed and one related flank",h$reduced_nonexon,sum(z$intron!="."),nrow(z))
  bar(4,6.9,5,7.9,blue);txt(5.6,7.4,"10,000 matched draws from nonexonic sequence",.9,grey)
  points(40,7.4,pch=19,col=rust);txt(41,7.4,"Observed count",.9,grey)
  txt(4,4.8,"Controls match scaffold, length and GC content. The family and exclusions were chosen after seeing the data.",.91,grey)
  txt(4,2.4,"Reference sequences from Noutoshi et al. (1998), AB013877.1 through AB013884.1.  Assembly GCF_000258705.1.",.84,grey)
}
png(file.path(root,"candidate-evidence.png"),width=2520,height=1814,res=180,bg="white")
draw();invisible(dev.off())
pdf(file.path(root,"candidate-evidence.pdf"),width=14,height=10.08,onefile=TRUE,useDingbats=FALSE,encoding="WinAnsi.enc")
draw();invisible(dev.off())
