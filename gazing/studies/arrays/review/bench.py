"""Prepare one centered comparison and nominal-repeat-period controls. No parameter fitting."""
from joins import *
import math
def run():
    # Take a fixed 256 bp window at the nearest grid position to each midpoint.
    # Also reproduce the earlier max score with the original +/- 128 bp match rule.
    data=[]; control=[]
    def sample(label,role,c,x,y,get,src,identity='-',period='-',rn='-',pct='-',count='-'):
        a=((x-128+31)//32)*32-128
        b=((y-1)//32)*32
        mid=((x+y+32)//64)*32-128
        head=a-11;end=b+256
        if head<0 or end>src:return False
        seq=get(head,end)
        if 'N' in seq:return False
        assert len(seq)==end-head and a<=mid<=b
        data.append(dict(label=label,role=role,id=c,start=x,end=y,first=a,last=b,mid=mid,origin=head,match=identity,period=period,RNA=rn,pct20to22=pct,n=count,dna=seq))
        return True
    allrep=rows(out/"repeat-overlap.tsv")
    core=rows(out/"structure.tsv")
    reps=collections.defaultdict(list)
    for r in allrep:
        if r['source']=='simpleRepeat':reps[r['label']].append(r)
    # For ties in overlap prefer the TRF period nearest the observed identity maximum.
    matched=[]
    for r,stats in zip(H,core):
        lab=r['label'];c=r['id'];x,y=int(r['start']),int(r['end'])
        tr=max(reps[lab],key=lambda q:(int(q["overlap"]),-abs(int(q["period"])-int(r["topLag1to100"]))))
        per=int(tr['period']);length=int(tr['end'])-int(tr['start'])
        assert sample(lab,"human",c,x,y,lambda a,b:dna(c,a,b),meta[c]['length'],tr['match'],per,pct=100*int(stats['in20to22'])/int(r['units']),count=r['units'])
        matched.append((lab,per,length,int(tr['match']),y-x,(x+y-int(tr['start'])*2)/(length*2)))
    # Same TRF period, tract length within a factor of two, identity within 10 pp.
    # Exclude regions near any candidate. Keep at most 100 nearby matches in covariate space.
    cand=collections.defaultdict(list);periods={t[1] for t in matched}
    with gzip.open(inp/"simpleRepeat.txt.gz","rt") as f:
        for line in f:
            v=line.split("\t")
            if v[1] not in meta or int(v[5]) not in periods: continue
            a,b=int(v[2]),int(v[3])
            if b-a<100 or any(use(v[1],a-10000,b+10000)):continue
            cand[int(v[5])].append((v[1],a,b,int(v[8])))
    for lab,per,length,match,span,frac in matched:
        options=[]
        for c,a,b,m in cand[per]:
            if abs(m-match)>10 or not 0.5*length<=b-a<=2*length:continue
            dist=abs(math.log2((b-a)/length))+abs(m-match)/10
            options.append((dist,c,a,b,m))
        used=[]
        for dist,c,a,b,m in sorted(options):
            if any(c==d and u<b+1000 and a<v+1000 for d,u,v in used):continue
            x=round(a+(b-a)*frac-span/2)
            if sample(lab,"control",c,x,x+span,lambda u,v:dna(c,u,v),meta[c]['length'],m,per):
                used.append((c,a,b))
                control.append(dict(label=lab,chr=c,start=a,end=b,period=per,match=m,distance=round(dist,5)))
            if len(used)==100:break
    save("control-regions",control)
    root=Path("local-data/conjectures")/"stage01/E"
    src={k:v.translate(letters).decode() for k,v in seqs("E")}
    for i,(r,e) in enumerate(zip(rows(root/"labels.tsv"),rows(root/"RNA.tsv"))):
        c=r['id'];x,y=int(r["start"]),int(r["end"])
        assert int(e['label'])==i
        widths=list(map(int,r['introns'].split(',')))
        pct=100*sum(20<=v<=22 for v in widths)/len(widths)
        sample('E'+str(i),'ciliate',c,x,y,lambda a,b:src[c][a:b],len(src[c]),rn=int(e['supported']),pct=pct,count=len(widths))
    save("window-input",data)
if __name__=="__main__":run()
