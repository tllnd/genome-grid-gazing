# Rscript gazing/studies/echo/figure.R local-data/echo
root = commandArgs(trailingOnly=TRUE)[1]
gettab = function(key) read.delim(file.path(root,paste0(key,".tsv")),check.names=FALSE)
test = subset(gettab("test_summary"),panel=="intron")
genome = rbind(gettab("genome"),gettab("extra_genome"),gettab("audit_genome"))
paper="#F9FAF7"; ink="#162E40"; muted="#4D6372"; teal="#00786B"; orange="#BB4E25"; grid="#D7E0DD"; pale="#E7F3ED"
png(file.path(root,"echo-results.png"),width=1900,height=1160,res=72,pointsize=20,bg=paper,
    type=if(Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
plot.new()
plot.window(xlim=c(0,1900),ylim=c(1160,0))
say=function(x,y,t,size=25,c=ink,b=FALSE,a=0) text(x,y,t,cex=size/20,col=c,font=if(b) 2 else 1,adj=c(a,.5))
rule=function(x,y,u,v,c=grid,w=2) segments(x,y,u,v,col=c,lwd=w)
box=function(x,y,u,v,c) rect(x,y,u,v,col=c,border=NA)
dot=function(x,y,c,r=1.6) points(x,y,bg=c,pch=21,col=paper,cex=r,lwd=1.6)
say(70,57,"DNA MATRIX    /    EPISTYLIS HENTSCHELI                                  GENOME GAZING   01",23,teal,TRUE)
say(68,133,"A longer echo helps. The 22-base spacing matters more.",56,ink,TRUE)
say(70,204,"One ciliate genome    /    248 candidate microexon arrays    /    109 sequence families    /    Structural matches only",29,muted)
rule(70,253,1826,253,ink)
say(70,314,"Changing the decay",37,ink,TRUE)
say(70,368,"Share of controls beaten on 49 reserved families",26,muted)
say(914,314,"Scanning the entire genome",37,ink,TRUE)
say(915,368,"Top 100 calls per method across 1.61 million windows",26,muted)
rule(857,304,857,964)
# Categorical x-axis for the tested settings.
at=c("original","slope_0.5","slope_1","slope_2","slope_3","slope_5","slope_8","slope_12","slope_20")
v=test$win[match(at,test$method)]*100
xx=seq(154,775,length.out=length(v)); yy=function(q) 810-(q-87)*74
for(p in 87:92) {
  rule(135,yy(p),800,yy(p))
  say(114,yy(p),paste0(p,"%"),21,muted,FALSE,1)
}
lines(xx,yy(v),col=teal,lwd=5)
for(i in 1:9){
  dot(xx[i],yy(v[i]),if(i==6) orange else teal,if(i==6) 2.35 else 1.65)
  say(xx[i],850,c("0.14","0.5","1","2","3","5","8","12","20")[i],22,if(i==6)orange else ink,i==6,.5)
}
for(i in c(1,6,9))say(xx[i],yy(v[i])-39,sprintf("%.1f%%",v[i]),24,if(i==6)orange else teal,TRUE,.5)
say(468,904,"Amplitude four bases back (% of current note)",25,ink,TRUE,.5)
say(468,951,"The first trailing base stays at 22.2%.",23,muted,FALSE,.5)
mods=c("original","slope_5","feedback_85","dna_graph_22","audio_graph_22","feedback55_graph22","feedback75_graph22","feedback85_graph22")
labs=c("Original Fourier","Fourier, 5% at lag 4","Fourier, 85% feedback","22-base graph, DNA","Graph, original echo","Graph, 55% feedback","Graph, 75% feedback","Graph, 85% feedback")
r=genome[match(mods,genome$method),]
box(1261,413,1282,434,teal);say(1297,424,"Arrays",23,teal,TRUE)
box(1462,413,1483,434,ink);say(1498,424,"Distinct families",23,ink,TRUE)
for(i in 1:8){
  y=487+(i-1)*64
  if(i==7)box(897,y-29,1830,y+29,pale)
  say(914,y,labs[i],25,ink,i==7)
  for(j in 1:2){
    k=c(r$hits[i],r$families[i])[j];col=c(teal,ink)[j]
    left=1261;right=left+6.17*k;yc=y+c(-12,12)[j]
    box(left,yc-8,right,yc+8,col)
    say(right+14,yc,as.character(k),21,col,TRUE)
  }
}
rule(70,1018,1826,1018,ink)
say(71,1067,"At 75% feedback, 35 of 80 matches came from one family. At 55%, 26 of 72 did.",28,ink,TRUE)
say(71,1118,"Each reserved family faced 32 GC-matched controls. The whole-genome comparison reuses the same assembly and is exploratory.",24,muted)
invisible(dev.off())
