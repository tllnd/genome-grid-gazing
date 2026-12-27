d=commandArgs(trailingOnly=TRUE)[1]
v=read.delim(file.path(d,"comparison.tsv"),check.names=FALSE)
ink="#142E3B"; light="#4D6372"; paper="#FAFBF8"; grid="#D9E2E0"
teal="#00786B"; slate="#516882"; gold="#A74B1D"
png(file.path(d,"campanella-transfer.png"),width=1720,height=1000,res=72,pointsize=20,bg=paper,
    type=if(Sys.info()[["sysname"]]=="Darwin") "quartz" else "cairo")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
plot.new()
plot.window(xlim=c(0,1720),ylim=c(1000,0))
say=function(x,y,t,s=25,c=ink,b=FALSE,a=0) text(x,y,t,cex=s/20,col=c,font=if(b) 2 else 1,adj=c(a,.5))
rule=function(x,y,u,v,c=grid,w=2) segments(x,y,u,v,col=c,lwd=w)
box=function(x,y,u,v,c) rect(x,y,u,v,col=c,border=NA)
say(64,52,"GENOME GRID     /     GENOME GAZING  01",22,teal,TRUE)
say(1652,52,"CILIATE TRANSFER     /     19 DEC 2026",22,light,TRUE,1)
say(64,122,"The echo helped in a second ciliate",55,ink,TRUE)
say(66,188,"Distinct DNA array families recovered in the top 100 calls with a fixed 22 bp graph",32,light)
rule(64,237,1656,237)
say(65,304,"Graph input",29,ink,TRUE)
say(65,346,"Feedback per delay",23,light)
order=c("dna_graph_22","dry_graph22","audio_graph_22","feedback55_graph22","feedback75_graph22")
ys=425+seq(0,4)*78
for(i in seq_along(ys))say(65,ys[i],c("Direct DNA","Audio, no echo","Audio, 28%","Audio, 55%","Audio, 75%")[i],28,if(i==5) teal else ink,i==5)
for(j in 1:2){
 k=c("E","C")[j]
 u=v[v$species==k,]
 u=u[match(order,u$method),]
 x=c(399,1060)[j]
 say(x,304,c("Epistylis hentscheli","Campanella sinica")[j],33,ink,TRUE)
 say(x,346,c("Development genome   /   109 families","Held-out genome   /   108 families")[j],23,light)
 for(r in seq(0,40,10)){
   pos=x+r*13.1
   rule(pos,388,pos,773,grid,1.6)
   say(pos,800,r,21,light,FALSE,.5)
 }
 for(i in seq_along(ys)){
   y=ys[i]; n=u$families[i]
   col=if(i<3) slate else if(i==5) teal else "#57A99B"
   box(x,y-20,x+n*13.1,y+20,col)
   say(x+n*13.1+13,y,n,30,if(i==5) teal else ink,TRUE)
 }
}
rule(64,848,1656,848)
say(65,896,"Excluding the largest Campanella family leaves 16 families at 75% feedback and 3 with direct DNA.",29,ink,TRUE)
say(65,952,"Matches use a 128 bp margin around each DNA-defined array. RNA evidence is needed to establish splicing.",25,light)
invisible(dev.off())
