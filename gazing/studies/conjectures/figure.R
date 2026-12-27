root <- Sys.getenv("ROOT")
read <- function(f) read.delim(file.path(root,f),check.names=FALSE)
retr <- read("retrieval.tsv")
p <- subset(read("P/lags.tsv"),period==21.95)
h <- read("H/result.tsv")
e <- subset(read("E/TGA.tsv"),set=="family" & frame==0)
u <- read("unions.tsv")
ink <- "#132C3F"; muted <- "#455F70"; line <- "#D7E0E3"; paper <- "#F8F8F5"
dna <- "#006B73"; audio <- "#C84B2D"; lag <- "#526492"
png(file.path(root,"stage01.png"),width=1800,height=1125,res=72,pointsize=20,bg=paper,
    type=if (Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
plot.new()
plot.window(xlim=c(0,1800),ylim=c(1125,0))
txt <- function(x,y,s,size=24,col=ink,b=FALSE,a=0) text(x,y,s,col=col,cex=size/20,font=if(b) 2 else 1,adj=c(a,.5))
rule <- function(x,y,x2,y2,col=line,l=2) segments(x,y,x2,y2,col=col,lwd=l)
box <- function(x,y,r,t,c) rect(x,y,r,t,col=c,border=NA)
pt <- function(x,y,col,n=2.1) points(x,y,pch=21,cex=n,col=paper,bg=col,lwd=1.7)
txt(68,50,"DNA MATRIX     /     STAGES 0 + 1                                   GENOME GAZING     /     SIX CONJECTURES",21,dna,TRUE)
txt(66,123,"Can a Fourier scan spot genomic structure?",55,ink,TRUE)
txt(69,186,"Three assemblies   /   49.47 million bases   /   1,765,351 windows   /   Three human cases with 199 controls each",27,muted)
rule(69,231,1730,231,ink,2)
txt(71,285,"01    A signal persists over distance",32,ink,TRUE)
txt(71,329,"Prevotella   /   Phase agreement at 21.95 bp",24,muted)
txt(71,366,"27 held-out blocks on NC_022111.1",23,muted)
x <- function(v) 155+(v-256)/1792*578
y <- function(v) 672-242*v/.1
for (tick in c(0,.025,.05,.075,.1)) {
  rule(150,y(tick),747,y(tick))
  txt(132,y(tick),if(tick==0)"0" else sprintf("%.3f",tick),20,muted,FALSE,1)
}
for (tick in c(256,512,1024,1536,2048)) txt(x(tick),704,tick,20,muted,FALSE,.5)
for (br in c("dna","audio")) {
  sub <- p[p$branch==br,]
  col <- if(br=="dna") dna else audio
  lines(x(sub$lag),y(sub$phase),col=col,lwd=5)
  pt(x(sub$lag),y(sub$phase),col,1.65)
}
txt(450,751,"Distance between windows (bp)",22,muted,FALSE,.5)
rule(820,268,820,753)
txt(879,285,"02    The search depends on the question",32,ink,TRUE)
txt(879,329,"Arrays recovered per review budget. Gray shows unmatched calls.",23,muted)
txt(879,366,"Unrestricted peaks recovered zero in both assemblies.",23,muted)
for (i in 1:2) {
  tag <- c("S","E")[i]
  m <- if(i==1) "short" else "wide"
  base <- c(884,1324)[i]
  z <- subset(retr,ref==tag & perMb==5)
  v <- z$hits[match(c(paste0("dna_",m),paste0("audio_",m),"lag"),z$method)]
  txt(base,435,c("Spyradenecus","Epistylis")[i],27,ink,TRUE)
  txt(base,474,c("10 calls   /   52 targets","100 calls   /   248 targets")[i],22,muted)
  for(j in 1:3){
    yy <- 540+67*(j-1)
    dx <- 295*v[j]/c(10,100)[i]
    box(base,yy-15,base+295,yy+15,"#E5E9EB")
    box(base,yy-15,base+dx,yy+15,c(dna,audio,lag)[j])
    txt(base+319,yy,v[j],27,ink,TRUE)
  }
  txt(base,748,c("21–23 bp band","21–24 bp band")[i],22,muted)
}
rule(70,793,1730,793)
for(i in 1:3){
 xx <- c(77,485,967)[i]
 box(xx,831,xx+26,857,c(dna,audio,lag)[i])
 txt(xx+44,845,c("Direct DNA spectrum","Synthesized audio spectrum","Base identity at a 22 bp offset")[i],25,ink,TRUE)
}
box(0,898,1800,1125,ink)
txt(70,943,"03    Human landmarks",29,"white",TRUE)
txt(70,999,"Rank out of 200",24,"#CEDBE2")
txt(70,1044,"1 is strongest",22,"#CEDBE2")
for(i in 1:3){
  xx <- c(335,610,890)[i]
  txt(xx,995,c("LINC03112","cXnorep39","SRL")[i],23,"white",TRUE)
  txt(xx,1044,paste(h$rank[(2*i-1):(2*i)],collapse="  /  "),34,"white",TRUE)
}
txt(335,1090,"DNA / audio     •     Coding scores for ORFs, phase change for SRL",20,"#CEDBE2")
rule(1122,935,1122,1084,"#526C7E")
txt(1170,943,"04    Joined ciliate exons",29,"white",TRUE)
txt(1170,996,sprintf("%d in-frame TGA stops vs %.1f expected",e$stops,e$mean),25,"white",TRUE)
txt(1170,1040,"109 families, 2,000 exon shuffles",23,"#CEDBE2")
txt(1170,1083,"Sequence evidence only. Translation is untested.",21,"#CEDBE2")
dev.off()
