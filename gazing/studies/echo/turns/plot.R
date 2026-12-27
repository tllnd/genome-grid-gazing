args = commandArgs(trailingOnly=TRUE)
root = args[1]
all = read.delim(file.path(root,'lag_scores.tsv'))
tst = subset(all,split=='test' & controls=='intron')
echo = subset(tst,method=='echo')
raw = subset(tst,method=='identity')
noise = read.delim(file.path(root,'noise.tsv'))
ink='#172F42';muted='#496375';teal='#007A70';amber='#B64D24';line='#D5DFDD';bg='#F8FAF7'
png(file.path(root,'helix-spacing.png'),width=1770,height=1370,res=72,pointsize=20,bg=bg,
    type=if(Sys.info()[['sysname']]=='Darwin')'quartz' else 'cairo')
par(mar=rep(0,4),xaxs='i',yaxs='i',family='sans')
plot.new()
plot.window(xlim=c(0,1770),ylim=c(1370,0))
say=function(x,y,s,z=23,col=ink,b=FALSE,a=0)text(x,y,s,adj=c(a,.5),font=if(b)2 else 1,col=col,cex=z/20)
rule=function(x,y,u,v,col=line,w=2,l=1) segments(x,y,u,v,col=col,lwd=w,lty=l)
dot=function(x,y,c,r=1.6)points(x,y,bg=c,pch=21,col=bg,lwd=2,cex=r)
X=function(x)145+x*28.7
say(65,53,'DNA MATRIX     /     EPISTYLIS HENTSCHELI                                          ECHO DISTANCE    01-53 BP',22,teal,TRUE)
say(64,124,'The echo shows no consistent full-turn advantage',52,ink,TRUE)
say(66,187,'49 array families on 28 contigs    /    32 GC-matched short-intron controls per family    /    One extra 10% echo at a time',26,muted)
rule(65,234,1705,234,ink)
say(65,289,'A    Which echo distances improve the ranking?',31,ink,TRUE)
dot(1123,289,amber);say(1150,289,'5, 15, 25, 35, 45',23,amber,TRUE)
dot(1415,289,teal);say(1442,289,'10, 20, 30, 40, 50',23,teal,TRUE)
say(65,335,'Average percentage of controls beaten by each candidate array. The dotted line marks the original 88.1% score.',24,muted)
Y=function(p)660-(p-85)*47
for(p in 85:90){
 rule(X(0),Y(p),X(53),Y(p));say(X(0)-17,Y(p),paste0(p,'%'),21,muted,FALSE,1)
}
rule(X(0),Y(88.074),X(53),Y(88.074),muted,2.5,3)
lines(X(echo$lag),Y(echo$win*100),col=ink,lwd=3.8)
for(d in c(1,seq(5,50,5))){
 col=if(d==1)ink else if(d%%10==0)teal else amber
 dot(X(d),Y(echo$win[d]*100),col,1.95)
 say(X(d),695,d,22,col,TRUE,.5)
}
say(X(45),Y(90.115)-32,'90.1%',22,amber,TRUE,.5)
say(896,746,'Added echo distance in bases',24,ink,TRUE,.5)
rule(65,796,1705,796)
say(65,853,'B    Where do bases actually repeat?',31,ink,TRUE)
say(65,899,'DNA identity in the array minus DNA identity in its controls, in percentage points. This check uses no audio or Fourier filter.',24,muted)
Z=function(p)1160-p*14.4
for(p in c(-4,0,4,8,12)){
 rule(X(0),Z(p),X(53),Z(p),if(p==0)muted else line,if(p==0)2.5 else 2)
 say(X(0)-17,Z(p),if(p>0)paste0('+',p)else p,21,muted,FALSE,1)
}
for(d in 1:53){
 h=raw$difference[d]*100
 col=if(d %in% c(21,22,43,44))teal else '#8CA4AE'
 rect(X(d)-10,min(Z(0),Z(h)),X(d)+10,max(Z(0),Z(h)),border=NA,col=col)
}
for(d in c(22,43))say(X(d),Z(raw$difference[d]*100)-28,paste0(d,' bp'),23,teal,TRUE,.5)
for(d in c(1,seq(5,50,5)))say(X(d),1248,d,22,muted,FALSE,.5)
say(895,1293,'Distance between bases',24,ink,TRUE,.5)
say(65,1341,'One possible 43-base pattern is two 20-base introns separated by alternating 1- and 2-base exons. The peaks alone cannot identify helix geometry.',22,muted)
invisible(dev.off())
