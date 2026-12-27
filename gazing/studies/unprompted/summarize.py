from common import *
import struct,heapq
metrics=[];detail=[];spectra=[];fixedrows=[]
for t in 'EC':
    by=defaultdict(list);labels=refs(t);lens=lengths(t)
    for r in labels:by[r['record']].append(r)
    picks=defaultdict(list)
    for r in read(d/(t+'-picks.tsv')):
        picks[r['method']].append((r['seq'],int(r['start']),int(r['period']),r['representation'],float(r['adjR2'])))
    # Use the archived fixed-period comparison if this is the small offline bundle.
    if (d/(t+'-panel.bin')).exists():
        rec=struct.Struct('=315f')
        candidates=defaultdict(list)
        with (d/(t+'-panel.bin')).open('rb') as f:
            for i,line in enumerate((d/(t+'-pos.tsv')).open()):
                k,a=line.strip().split('\t');v=rec.unpack(f.read(rec.size))
                for h,m in [(0,'DNA'),(4,'echo75')]:
                    for p in (22,43):
                        score=v[h*63+p-2]
                        u=(score,-i,k,int(a),p,m)
                        x=candidates[m+str(p)]
                        if len(x)<12000:heapq.heappush(x,u)
                        elif u>x[0]:heapq.heapreplace(x,u)
            assert not f.read(1)
        for name,x in sorted(candidates.items()):
            seen=defaultdict(list)
            for score,_,k,a,p,m in sorted(x,reverse=True):
                if any(abs(a-y)<1256 for y in seen[k]):continue
                seen[k].append(a)
                picks[name].append((k,a,p,m,score))
                fixedrows.append((t,name,k,a,p,m,score))
                if len(picks[name])==100:break
            assert len(picks[name])==100
    else:
        for r in read(d/'fixed.tsv'):
            if r['species']==t:picks[r['method']].append((r['seq'],int(r['start']),int(r['period']),r['representation'],float(r['adjR2'])))
    for m,v in picks.items():
        used=set();recov=[];ft=Counter();out=[]
        for i,(k,a,p,h,score) in enumerate(v[:1000],1):
            mid=a+128
            choices=[]
            for lab in by[k]:
                x=int(lab['start0']);y=int(lab['end0'])
                gap1=max(0,x-mid,mid-y+1)
                if gap1<=128 and lab['key'] not in used:choices.append((gap1,abs(x+y-1-2*mid),lab['key'],lab))
            r=min(choices)[-1] if choices else {}
            half=int(hashlib.sha256(k.encode()).hexdigest(),16)%2
            edge=min(a,lens[k]-a-256)
            if r:used.add(r['key']);recov.append(r)
            ft[p]+=1
            out.append((p,half,r,edge))
            detail.append((t,m,i,k,a,a+256,p,h,format(score,'.9g'),edge,half,r.get('key',''),r.get('family',''),r.get('RNA_words',''),r.get('raw_words','')))
            if i in [100,1000]:
                metrics.append((t,m,i,len(used),len({r['family'] for r in recov}),sum(int(r['RNA_words'])>0 for r in recov),sum(int(r['raw_words'])>0 for r in recov),sum(e<=256 for _,_,_,e in out),ft[22],ft[43]))
        if len(v)>=1000:
            for p in range(2,65):
                vv=[(half,r,edge) for q,half,r,edge in out if q==p]
                rr=[r for _,r,_ in vv if r]
                spectra.append((t,m,p,len(vv),sum(half==0 for half,_,_ in vv),sum(half==1 for half,_,_ in vv),sum(edge<=256 for _,_,edge in vv),len(rr),len({r['family'] for r in rr}),sum(int(r['RNA_words'])>0 for r in rr),sum(int(r['raw_words'])>0 for r in rr)))
if fixedrows:write(d/'fixed.tsv','species method seq start period representation adjR2',fixedrows)
write(d/'survey.csv','species method calls arrays families RNA raw_RNA at_edge lag22 lag43',metrics)
write(d/'periods.csv','species method spacing count split0 split1 at_edge arrays families RNA raw_RNA',spectra)
write(d/'ranked.csv','species method rank contig start0 end0 spacing representation adjR2 edge_bp split target family RNA_words raw_words',detail)
for x in metrics:print(*x)
for x in spectra:
    if x[1] in ('DNA','audioBest','echo75') and x[3]>=70: print(*x)
