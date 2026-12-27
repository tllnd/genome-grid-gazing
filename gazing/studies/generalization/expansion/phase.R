library(grid)
res <- "local-data/generalization/expansion/results"
z <- read.delim(file.path(res,"dyadCheck.tsv"))
p <- subset(z,model=="phase")
m <- subset(z,model=="magnitude")
png(file.path(res,"yeast-phase.png"),width=1760,height=1040,res=144,type=if(Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo",bg="#FBFAF6")
grid.newpage()
ink="#132F40";slate="#475E6E";green="#006F64";orange="#C15125";linecol="#D9E0DF"
txt=function(x,y,s,sz=11,col=ink,b=FALSE,j="left")grid.text(s,x,1-y,just=c(j,"center"),gp=gpar(fontfamily="Helvetica",fontsize=sz,col=col,fontface=if(b)"bold" else "plain"))
line=function(x,y,a,b,col=linecol,lw=1,lty=1)grid.lines(c(x,a),1-c(y,b),gp=gpar(col=col,lwd=lw,lty=lty,lineend="round"))
dot=function(x,y,col,sz=1.4)grid.circle(x,1-y,r=unit(sz,"mm"),gp=gpar(fill=col,col="white",lwd=1))
txt(.052,.055,"GENOME GRID     /     YEAST NUCLEOSOMES",10.2,green,TRUE)
txt(.945,.055,"21,068 centers     /     chromosomes XIII–XVI",10.2,slate,FALSE,"right")
txt(.052,.133,"A half-turn shift is easier to detect than a full turn",24,ink,TRUE)
txt(.052,.199,"How often did the sequence score favor the measured center over a nearby position?",13,slate)
fx=function(x).089+.835*(x-1)/24
fy=function(x).748-(x-.50)*1.50
for(y in seq(.5,.8,.1)){
 line(.085,fy(y),.933,fy(y),if(y==.5)slate else linecol,if(y==.5)1.6 else 1,if(y==.5)2 else 1)
 txt(.073,fy(y),sprintf("%.0f%%",100*y),10,slate,FALSE,"right")
}
for(x in c(1,5,10,15,20,25)){
 line(fx(x),.304,fx(x),.757,linecol,.75)
 txt(fx(x),.793,as.character(x),11,ink,FALSE,"center")
}
txt(.506,.854,"Distance from the measured center (bp)",11,ink,TRUE,"center")
draw=function(q,col){
 grid.lines(fx(q$offset),1-fy(q$win),gp=gpar(col=col,lwd=3.4))
 dot(fx(q$offset),fy(q$win),col,1.15)
}
draw(m,orange);draw(p,green)
for(x in seq(5,25,5)){
 y=p$win[x];dot(fx(x),fy(y),green,1.75)
 txt(fx(x),fy(y)+ifelse(x%%10==0,.040,-.041),sprintf("%.1f%%",100*y),10,green,TRUE,"center")
}
line(.088,.258,.118,.258,green,3.7);txt(.13,.258,"Fourier phase at 10.25 bp",10.5,green,TRUE)
line(.39,.258,.42,.258,orange,3.7);txt(.432,.258,"Magnitude at the same period",10.5,orange,TRUE)
line(.72,.258,.75,.258,slate,1.5,2);txt(.762,.258,"Chance",10.5,slate)
line(.052,.896,.946,.896)
txt(.052,.935,"Training chromosomes determined the period. Each comparison uses both shift directions and only the outer DNA flanks.",9.7,slate)
txt(.052,.97,"Source data from Brogaard et al., Nature (2012), supplementary dyad map. Scores from the local analysis.",9.5,slate)
dev.off()
