# Vector plots and matching raster previews, using only base R.
args <- commandArgs(TRUE)
out <- if(length(args)) args[1] else "local-data/fourier"
path <- function(name) file.path(out,name)
read_tab <- function(name) read.delim(path(paste0(name,".tsv")))
metrics <- subset(read_tab("metrics"), group=="test")
edges <- read_tab("edge-metrics")
prof <- subset(read_tab("profiles"), task=="cds")
seg <- read_tab("segments")
peaks <- read_tab("peaks")
truth <- subset(read_tab("truth"), task=="cds")
d <- read.delim(gzfile(path("scores.tsv.gz")),colClasses=c("character","character",rep("numeric",17)))
audio <- subset(metrics,task=="cds" & model=="audio")
gene <- subset(metrics,task=="gene" & model=="audio")
stopifnot(file.info(path("audio-power.f32le"))$size == nrow(d)*129*4)
ink <- "#142F43"; muted <- "#496476"; rule <- "#D7E2E7"; teal <- "#007C76"
navy <- "#28519B"; amber <- "#B95322"; bg <- "#F1F6F6"
num <- function(x) format(x, big.mark=",",trim=TRUE,scientific=FALSE)
pct <- function(x) sprintf("%.1f%%",100*x)
txt <- function(x,y,s,pt=10,col=ink,bold=FALSE,align=0)
  text(x,y,s,cex=pt/10,col=col,font=if(bold)2 else 1,adj=c(align,0.5))
line <- function(x1,y1,x2,y2,col=rule,w=1,type=1) segments(x1,y1,x2,y2,col=col,lwd=w,lty=type)
boxfill <- function(x,y,r,b,color) rect(x,y,r,b,border=NA,col=color)
page <- function(title,detail,n) {
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend=1,fg=ink,bg="white",family="Helvetica")
  plot.new()
  plot.window(c(0,1200),c(850,0))
  txt(48,33,"GENOME GRID    /    DNA KEYS                                     FOURIER PILOT",9,teal,TRUE)
  txt(1152,33,sprintf("HUMAN    /    GRCh38    +    GENCODE 49          %02d",n),9,muted,TRUE,1)
  txt(48,78,title,21,ink,TRUE)
  txt(48,117,detail,11,muted)
  line(48,145,1152,145)
}
panel <- function(x,y,id,title,sub) {
  txt(x,y,id,12,teal,TRUE)
  txt(x+29,y,title,12,ink,TRUE)
  txt(x,y+29,sub,9.5,muted)
}
footer <- function(note) {
  line(48,792,1152,792)
  txt(48,820,note,9,muted)
}
summary_plot <- function() {
  page("DNA Keys detects coding patterns but misses whole-gene boundaries",
       paste0(num(audio$centers)," held-out positions on chr19-22. Each score uses a 256-base window sampled every 32 bases."),1)
  panel(48,180,"A","Ranking positions by coding potential",
        "Average precision for coding sequence (CDS). Higher is better.")
  models <- c("dna","audio","both","triplet","tones","shuffle")
  labs <- c("Direct DNA spectrum","Audio spectrum","DNA + audio","Audio triplet band","Tone proportions","Shuffled beats")
  colors <- c(navy,teal,muted,muted,muted,amber)
  bar <- function(x) 226+672*x
  line(bar(audio$prevalence),226,bar(audio$prevalence),421,muted,1,3)
  for(i in seq_along(models)) {
    v <- metrics$ap[metrics$task=="cds" & metrics$model==models[i]]
    y <- 241+32*(i-1)
    txt(48,y,labs[i],9.4,ink,i==2)
    boxfill(bar(0),y-8,bar(v),y+8,colors[i])
    txt(bar(v)+10,y,sprintf("%.3f",v),9.5,colors[i],TRUE)
  }
  txt(48,449,paste("Dotted line marks the CDS fraction of",pct(audio$prevalence)),9.2,muted)
  panel(624,180,"B","The score rises inside coding segments",
        "Mean model score around annotated CDS edges. Exits are mirrored.")
  px <- function(z) 678+(z+384)*467/768
  py <- function(z) 396-z*875
  for(t in c(0,0.05,0.10,0.15)) {
    line(678,py(t),1145,py(t))
    txt(667,py(t),sprintf("%.2f",t),9,muted,FALSE,1)
  }
  line(px(0),235,px(0),396,muted,1.2,2)
  for(m in c("shuffle","audio","dna")) {
    s <- subset(prof,model==m)
    z <- sapply(split(s,s$offset),function(a) weighted.mean(a$mean_score,a$edges))
    lines(px(as.numeric(names(z))),py(z),col=c(shuffle=amber,audio=teal,dna=navy)[m],
          lwd=c(shuffle=2.3,audio=3,dna=1.8)[m],lty=if(m=="dna")2 else 1)
  }
  for(k in c(-384,-192,0,192,384)) txt(px(k),415,if(k>0) paste0("+",k) else k,9,muted,FALSE,0.5)
  txt(911,442,"Distance from edge (bp), positive toward the CDS",9,muted,FALSE,0.5)
  txt(702,246,"Audio",9,teal,TRUE)
  txt(772,246,"DNA",9,navy,TRUE)
  txt(825,246,"Shuffled",9,amber,TRUE)
  line(48,474,1152,474)
  panel(48,511,"C","Longer segments are easier to find",
        "Fraction of CDS segments with at least one positive audio call.")
  groups <- cut(seg$length_bp, c(0,63,127,255,511,Inf))
  labs <- c("1-63 bp","64-127","128-255","256-511","512 or more")
  for(i in 1:5) {
    f <- seg$called[as.integer(groups)==i]
    ratio <- mean(f>0)
    y <- 577+(i-1)*34
    txt(48,y,labs[i],9.5)
    boxfill(162,y-9,432,y+9,bg)
    boxfill(162,y-9,162+270*ratio,y+9,teal)
    txt(446,y,sprintf("%.0f%%",100*ratio),10,teal,TRUE)
    txt(565,y,sprintf("%d / %d",sum(f>0),length(f)),9,muted,FALSE,1)
  }
  txt(48,754,sprintf("%d of %d segments detected. %d had no sampled center.",
                    sum(seg$called>0),nrow(seg),sum(seg$centers==0)),9.4,muted)
  panel(624,511,"D","Boundary calls carry a high error rate",
        "One-to-one matches in the same direction within 64 bp.")
  for(i in 1:2) {
    a <- subset(edges,model=="audio" & task==c("cds","gene")[i])
    y <- 585+82*(i-1)
    txt(624,y,c("CDS edges","Gene edges")[i],10.5,ink,TRUE)
    txt(1148,y,paste(num(a$hit),"of",num(a$hit+a$miss),"found"),11,teal,TRUE,1)
    txt(624,y+28,paste0(num(a$extra)," extra calls    /    ",pct(a$precision)," precision    /    ",pct(a$recall)," recall"),9.5,muted)
    if(i==1) line(624,y+54,1152,y+54)
  }
  txt(624,754,sprintf("Whole-gene AUROC was %.3f. A random ranking scores 0.500.",gene$auc),9.4,muted)
  footer("Train on chr11-16, select cutoffs on chr17-18, test on chr19-22. Overlapping windows share signal. All results are descriptive.")
}

# Read consecutive spectrogram rows centered on the best scoring run per
# test tract. The lookup also checks the score table against the scan order.
selected <- peaks[match(paste0("chr",19:22),peaks$chr),]
stopifnot(all(selected$peak0==c(41264640,45487456,33027520,36288832)))
labels <- c("HNRNPUL1","No annotated CDS","OLIG2","MYH9")
colors <- colorRampPalette(c("#101F38","#1C4363","#197C8A","#50B7AB","#F3E58A","#FFF8DA"))(256)
extract <- function(i) {
  r <- selected[i,]
  j <- which(d$chr==r$chr & d$center0==r$peak0)
  stopifnot(length(j)==1,d$cds_audio[j]==max(d$cds_audio[d$chr==r$chr]))
  ix <- j+(-40:40)
  s <- d[ix,]
  stopifnot(all(s$chr==r$chr))
  con <- file(path("audio-power.f32le"),"rb")
  on.exit(close(con))
  seek(con,where=(ix[1]-1)*129*4)
  p <- matrix(readBin(con,numeric(),n=129*length(ix),size=4,endian="little"),nrow=129)
  stopifnot(max(abs(colSums(p)-1))<1e-6)
  list(x=s$center0, y=s$cds_audio, z=s$cds_shuffle, p=p, chr=r$chr, center=r$peak0)
}
examples <- lapply(1:4,extract)
trace_plot <- function(){
  page("The highest model score falls outside annotated coding sequence",
       "Top audio score per test interval. Each panel shows the CDS score (top) and Fourier power (bottom) across 2,560 bases.",2)
  for(i in 1:4){
    e <- examples[[i]]
    x <- if(i%%2) 48 else 624
    y <- if(i<=2) 181 else 492
    a <- x+53
    b <- x+521
    px <- function(centers) a+(centers-e$center+1280)*(b-a)/2560
    py <- function(score) y+146-94*score
    tx <- paste0(e$chr, "   /   ",labels[i])
    txt(x,y,tx,12,ink,TRUE)
    txt(b,y,sprintf("Peak  %.3f",max(e$y)),10.5,if(i==2) amber else teal,TRUE,1)
    txt(x,y+27,paste0("Center at ",num(e$center+1)," bp"),9.5,muted)
    ann <- truth[truth$chr==e$chr & truth$end0>min(e$x) & truth$start0<=max(e$x),]
    if (nrow(ann)) for (r in seq_len(nrow(ann))) {
      lo <- max(a,px(ann$start0[r])); hi <- min(b,px(ann$end0[r]))
      boxfill(lo,py(1),hi,py(0),"#E4EAF8")
      boxfill(lo,py(0)+4,hi,py(0)+10,navy)
    }
    for(k in c(0,0.5,1)){
      line(a,py(k),b,py(k))
      txt(a-10,py(k),sprintf("%.1f",k),8.5,muted,FALSE,1)
    }
    line(a,py(audio$cutoff),b,py(audio$cutoff),muted,1.2,2)
    lines(px(e$x),py(e$z),col=amber,lwd=1.6)
    lines(px(e$x),py(e$y),col=teal,lwd=2.7)
    top <- y+166; bottom <- y+252
    vals <- pmin(1,e$p[129:1,]/0.045)
    # Half-width first and last pixels align each heatmap cell with its score.
    img <- as.raster(matrix(colors[1+floor(vals*255)],nrow=129))
    half <- (b-a)/160
    clip(a,b,bottom,top)
    rasterImage(img,a-half,bottom,b+half,top,interpolate=FALSE)
    clip(0,1200,850,0)
    for(k in c(0,1/3,0.5)) {
      pos <- bottom-(bottom-top)*(k*256+0.5)/129
      txt(a-10,pos,if(k==1/3) "1/3" else k,8.5,if(k==1/3)teal else muted,k==1/3,1)
      if(k==1/3) line(a-7,pos,a,pos,teal,2)
    }
    for(k in c(-1280,-640,0,640,1280)) txt(px(e$center+k),bottom+19,if(k>0) paste0("+",k) else k,8.5,muted,FALSE,0.5)
  }
  footer("Horizontal axis in bp from each peak (1-based center). Heatmap frequency in cycles per base.")
  txt(872,820,"Power",9,muted,TRUE,1)
  txt(897,820,"0",9,muted,FALSE,1)
  rasterImage(as.raster(matrix(colors,nrow=1)),909,827,1084,813)
  txt(1096,820,"4.5%+",9,muted)
  # Directly key the traces beside each set of coordinates.
  for(x in c(48,624)) for(y in c(208,519)){
    txt(x+227,y,"Audio",9,teal,TRUE)
    txt(x+284,y,"Shuffled",9,amber,TRUE)
    txt(x+359,y,"CDS",9,navy,TRUE)
    txt(x+408,y,"- -  Cutoff",9,muted)
  }
}
for (name in c("summary","traces")) {
  draw <- if(name=="summary") summary_plot else trace_plot
  pdf(path(paste0(name,".pdf")),width=12,height=8.5,pointsize=10,useDingbats=FALSE)
  draw()
  dev.off()
  png(path(paste0(name,".png")),width=12,height=8.5,units="in",res=160,pointsize=10)
  draw()
  dev.off()
}
