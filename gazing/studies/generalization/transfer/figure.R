library(grid)
d <- "local-data/generalization/transfer-v1"
r <- file.path(d,"results")
read <- function(z) read.delim(file.path(r,paste0(z,".tsv")),check.names=FALSE)
near <- subset(read("near92"),definition=="primary")
m <- subset(read("methyl"),assay=="EM")
k <- read.delim(file.path(d,"fit/training_contrasts.tsv"))
c1 <- "#152D40"; c2 <- "#506476"; teal <- "#047966"; gold <- "#C55125"; light <- "#DCE5E9"
png(file.path(r,"transfer.png"),width=1900,height=1300,res=144,type=if (Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo",bg="#FBFCFA",pointsize=12)
grid.newpage()
gp <- function(cl,sz,b) gpar(fontfamily="Helvetica",fontface=if(b)"bold" else "plain",fontsize=sz,col=cl)
txt <- function(x,y,s,sz=12,cl=c1,b=FALSE,j="left") grid.text(s,x,1-y,just=c(j,"center"),gp=gp(cl,sz,b))
line <- function(x,y,a,v,cl=light,lw=1) grid.lines(c(x,a),1-c(y,v),gp=gpar(col=cl,lwd=lw,lineend="round"))
box <- function(x,y,w,h,cl) grid.rect(x+w/2,1-y-h/2,w,h,gp=gpar(col=NA,fill=cl))
dot <- function(x,y,w,cl) grid.circle(x,1-y,r=unit(w,"mm"),gp=gpar(fill=cl,col=NA))
txt(.048,.050,"GENOME GRID     /     TRANSFER STUDY                                         20 DEC 2026",10,teal,TRUE)
txt(.048,.106,"What carried over from ciliate microexons?",24,c1,TRUE)
line(.048,.155,.952,.155,c1,2)
txt(.048,.200,"01    Fungal exon arrays",16,c1,TRUE)
txt(.048,.246,"Rank of the one strict Alternaria candidate",12,c2)
txt(.048,.279,"among 267,774 windows before merging nearby hits",11,c2)
txt(.048,.336,"Frozen model or search",10,c2,TRUE)
txt(.460,.336,"Raw rank",10,c2,TRUE,"right")
keys <- c("fit_DNA","fit_echo28","identityAuto","echo75Auto","echo28Auto","DNAAuto","echo75Fixed")
labels <- c("Fitted DNA graph","Fitted graph, 28% echo","Best DNA identity lag","Best graph lag, 75% echo","Best graph lag, 28% echo","Best DNA graph lag","Fixed 22 bp, 75% echo")
for(i in seq_along(keys)){
 y <- .380+(i-1)*.053
 if(i%%2==1)box(.045,y-.024,.424,.048,"#EEF3F3")
 txt(.052,y,labels[i],11,c1,i==2)
 txt(.46,y,format(near$best_raw_rank[match(keys[i],near$method)],big.mark=","),12,if(i<=2)teal else c1,TRUE,"right")
}
txt(.048,.768,"The winning spacing at this locus was 68 bp.",11,teal,TRUE)
txt(.048,.807,"No strict candidate in Neurospora.",11,c2)
line(.493,.185,.493,.854,light,1.7)
txt(.525,.200,"02    Cytosine methylation",16,c1,TRUE)
txt(.525,.246,"Held-out average precision in Naegleria",12,c2)
txt(.525,.279,"14,104 measured sites in DMSO-selected regions",11,c2)
x <- function(v) .718+.197*v/.4
for(v in c(0,.1,.2,.3,.4)){
 line(x(v),.352,x(v),.723,light)
 txt(x(v),.330,sprintf("%.1f",v),9.5,c2,FALSE,"center")
}
key <- c("DNAGraph","echo28Graph","DNAFT","echo28FT","publishedOR","DNAPosition","echo28Position")
label <- c("DNA graph","Graph + echo","DNA Fourier","Fourier + echo","Two-offset rule","DNA positions","Positions + echo")
for(i in seq_along(key)){
 y <- .380+(i-1)*.053;v <- m$AP[match(key[i],m$method)];cl <- if(i%in%c(2,4,7))gold else teal
 txt(.525,y,label[i],10.5,c1,i==7)
 line(x(0),y,x(v),y,cl,3.8);dot(x(v),y,1.5,cl)
 txt(.952,y,sprintf("%.3f",v),10,c1,TRUE,"right")
}
txt(.525,.768,"Observed AP difference with echo   +0.011",11,gold,TRUE)
txt(.525,.807,"95% bootstrap interval  −0.003 to +0.026",11,c2)
box(.045,.861,.911,.100,c1)
txt(.062,.892,"Methylation labels revealed G at −9 and −10. A genome-wide pair search ranked these spacings 168th and 60th.",11,"white",TRUE)
txt(.062,.932,"All four fitted graphs ranked the fungal locus first. The methylation comparison uses 28% feedback and resamples whole contigs.",9.6,"#DFE9EA")
dev.off()
