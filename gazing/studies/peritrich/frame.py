"""Exploratory exact conditional depletion of T-GA with a fixed number of complete pairs per interval."""
from util import *
from math import comb
root=Path(sys.argv[1])
def pair(ex):
    if len(ex[0])==2:ex=ex[1:]
    return ex[:2*(len(ex)//2)]
def score(rs):
    pm=[1.0];codons=0;tot=[0,0,0]
    for r in rs:
        e=pair(r['exons'].split(','));n=len(e)//2
        assert all(len(a)==1 and len(b)==2 for a,b in zip(e[::2],e[1::2]))
        a=e[::2].count('T');b=e[1::2].count('GA')
        s=''.join(e);codons+=n
        for j in range(3):tot[j]+=sum(s[i:i+3]=='TGA' for i in range(j,len(s)-2,3))
        q=[comb(a,i)*comb(n-a,b-i)/comb(n,b) for i in range(min(a,b)+1)]
        if len(q)>1:
            v=[0.]*(len(pm)+len(q)-1)
            for j,prob in enumerate(q):
                for k,o in enumerate(pm):v[j+k]+=o*prob
            pm=v
    assert abs(sum(pm)-1)<1e-9
    return [len(rs),codons,*tot,sum(i*p for i,p in enumerate(pm)),sum(pm[:tot[0]+1])]
outputs=[]
for t in pairs:
    y=read(root/t/'targets.tsv')
    if not y:continue
    for subset in ('all','family','unambiguousFamily','echoFamily'):
        rs=y
        if subset=='unambiguousFamily':rs=[r for r in rs if r['ambiguous']=='0']
        if subset=='echoFamily':
            hits={r['label'] for r in read(root/t/'matches.tsv') if r['method']=='echo' and r['margin']=='128'}
            rs=[r for r in rs if r['label'] in hits]
        if subset!='all':
            fam={}
            for r in sorted(rs,key=lambda x:-int(x['units'])):fam.setdefault(r['family'],r)
            rs=list(fam.values())
        if rs:outputs.append([t,subset,*score(rs)])
write(root/'frame.tsv','tag subset intervals pairs TGA frame1 frame2 expected pLower',outputs)
