"""Sensitivity to reassigning contigs, keeping the same assembled genomes and peak lists."""
from common import *
rows=[]
for t in 'EC':
    ns=lengths(t)
    base=read(d/(t+'-picks.tsv'))
    for m in ('DNA','echo75','audioBest'):
        v=[(r['seq'],min(int(r['start']),ns[r['seq']]-int(r['end'])),int(r['period'])) for r in base if r['method']==m]
        for repeat in range(1,101):
            side={};pair=[]
            for h in [0,1]:
                freq=Counter();n=0
                for k,edge,p in v:
                    if k not in side:side[k]=int(hashlib.sha256((str(repeat)+'/'+k).encode()).hexdigest(),16)%2
                    if side[k]!=h:continue
                    n+=1
                    if edge>256:freq[p]+=1
                    if n==500:break
                assert n==500
                pair.append(min(freq,key=lambda p:(-freq[p],p)))
            rows.append((t,m,repeat,*pair))
        q=rows[-100:]
        print(t,m,'both halves agree',Counter(a[-1] for a in q if a[-1]==a[-2]),'any half',Counter(p for a in q for p in a[-2:]).most_common(5))
write(d/'resplits.csv','species model trial half0 half1',rows)
