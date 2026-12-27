"""Post hoc screen. Each half proposes a spacing for the other half without labels."""
from common import *
import struct,heapq
def split(k):return int(hashlib.sha256(k.encode()).hexdigest(),16)%2
screen=[];votes=[];evidence=[];cross=[]
for t in 'EC':
    sizes=lengths(t)
    methods=['DNA','echo75','audioBest']
    ranks=read(d/(t+'-picks.tsv'))
    ps={}
    for m in methods:
        for h in (0,1):
            # rank all peaks in the training half first, then exclude windows near a contig end
            z=[r for r in ranks if r['method']==m and split(r['seq'])==h][:500]
            assert len(z)==500
            inner=[r for r in z if min(int(r['start']),sizes[r['seq']]-int(r['end']))>256]
            freq=Counter(int(r['period']) for r in inner)
            a,b=sorted(freq,key=lambda p:(-freq[p],p))[:2]
            votes.append((t,m,h,len(z),len(inner),a,freq[a],b,freq[b]))
            ps[m,1-h]=a
    # Same nominated spacings for both encodings, to isolate representation effects.
    for h in (0,1):
        for m in ['matchedDNA','matched75']:
            ps[m,h]=ps['audioBest',h]
    methods=methods+['matchedDNA','matched75']
    if (d/(t+'-panel.bin')).exists():
        pools=defaultdict(list)
        rec=struct.Struct('=315f')
        with (d/(t+'-panel.bin')).open('rb') as fp:
            for i,line in enumerate((d/(t+'-pos.tsv')).open()):
                k,a=line.rstrip().split('\t');a=int(a)
                data=fp.read(rec.size)
                if min(a,sizes[k]-a-256)<=256:continue
                h=split(k)
                for m in methods:
                    p=ps[m,h]
                    if m in ('DNA','matchedDNA'):ch=0
                    elif m in ('echo75','matched75'):ch=4
                    else:ch=max(range(1,5),key=lambda v:struct.unpack_from('=f',data,4*(v*63+p-2))[0])
                    val=struct.unpack_from('=f',data,4*(ch*63+p-2))[0]
                    x=val,-i,k,a,p,ch
                    v=pools[m,h]
                    if len(v)<2000:heapq.heappush(v,x)
                    elif x>v[0]:heapq.heapreplace(v,x)
        for (m,h),pool in sorted(pools.items()):
            used=defaultdict(list);rank=0
            for val,_,k,a,p,ch in sorted(pool,reverse=True):
                if any(abs(a-z)<1256 for z in used[k]):continue
                used[k].append(a);rank+=1
                screen.append((t,m,h,rank,k,a,p,['DNA','dry','echo25','echo50','echo75'][ch],val))
                if rank==50:break
            assert rank==50
    else:
        for r in read(d/'cross-locked.tsv'):
            if r['species']==t:
                assert ps[r['model'],int(r['test_half'])]==int(r['period'])
                screen.append((t,r['model'],int(r['test_half']),int(r['rank']),r['seq'],int(r['start']),int(r['period']),r['choice'],float(r['score'])))
write(d/'votes.csv','species model nomination_half peaks internal spacing count runner_up count_2',votes)
write(d/'cross-locked.tsv','species model test_half rank seq start period choice score',screen)
for t in 'EC':
    by=defaultdict(list)
    for lab in refs(t):by[lab['record']].append(lab)
    for m in methods:
        used=set();records=[]
        for tag,model,h,rank,k,a,p,ch,val in screen:
            if tag!=t or model!=m:continue
            choices=[];mid=a+128
            for r in by[k]:
                if r['key'] in used:continue
                x=int(r['start0']);y=int(r['end0']);dist=max(0,x-mid,mid-y+1)
                if dist<=128:choices.append((dist,abs(x+y-1-2*mid),r['key'],r))
            label=min(choices)[-1] if choices else {}
            if label:used.add(label['key']);records.append(label)
            evidence.append((tag,model,h,rank,k,a,p,ch,label.get('key',''),label.get('family',''),label.get('RNA_words',''),label.get('raw_words','')))
        valid=[x for x in records if int(x['RNA_words'])]
        cross.append((t,m,','.join(str(x[5]) for x in votes if x[0]==t and x[1]==('audioBest' if m.startswith('matched') else m)),len(records),len({x['family'] for x in records}),len(valid),len({x['family'] for x in valid}),sum(int(x['raw_words'])>0 for x in records)))
write(d/'cross-check.csv','species model test_half rank contig start0 period choice target family RNA_words raw_words',evidence)
write(d/'cross-summary.csv','species model nominated_spacings arrays families RNA RNA_families raw_RNA',cross)
print(*votes,*cross,sep='\n')
