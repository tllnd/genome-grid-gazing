"""Search flexible splice chains in all unmatched windows plus a positive comparison panel."""
from common import *
from functools import lru_cache
alls=[]; elig={};genqry=set();counts=[]
for t in 'EC':
    geno=seqs(t)
    allrows=list(audit_windows(t));alls.extend(allrows)
    found=defaultdict(list)
    for _,m,i,k,a,b,dist,key,out,far in allrows:
        if not out:continue
        L=max(0,a-128);R=min(len(geno[k]),b+128)
        region=geno[k][L:R];wid=t+('A' if m=='echo' else 'D')+str(i).zfill(3)
        for strand,x in [('+',region),('-',rc(region))]:
            n=len(x)
            @lru_cache(None)
            def ends(j):
                return [h for h in range(j+15,min(n,j+35)+1) if x[h-2:h]=='AG' and 'N' not in x[j:h]]
            @lru_cache(None)
            def nxt(h):
                return [(j,y) for j in range(h+1,h+7) if x[j:j+2]=='GT' for y in ends(j)]
            def walk(intr,ex,core,shift):
                j=intr[0][0];h=intr[-1][1];wl=len(core)
                if len(intr)>=4 and sum(u<=2 for u in ex)*2>=len(ex):
                    st,en=(L+j,L+h) if strand=='+' else (R-h,R-j)
                    if min(en,b)>max(st,a):
                        for left in range(max(3,30-wl-n+h),min(j,27-wl)+1):
                            right=30-wl-left
                            if max(left,right)<10:continue
                            f=x[j-left:j];g=x[h:h+right]
                            obs=f+core+g;null=f+shift+g
                            if 'N' in obs or len(set(obs))<3:continue
                            assert len(obs)==len(null)==30
                            path=','.join(str(q-p) for p,q in intr)
                            lens=','.join(map(str,ex))
                            q=canon(obs)
                            store=found[q]
                            if len(store)<8 or store[-1][0]!=wid:
                                store.append((wid,k,st,en,strand,path,lens,core,left,right,obs,canon(null)))
                if wl>=17 or len(intr)>=12:return
                for v,w in nxt(h):
                    if wl+v-h<=17 and (v-h<=3 or not any(u>3 for u in ex)) and 'N' not in x[h:v]:
                        walk(intr+[(v,w)],ex+[v-h],core+x[h:v],shift+x[h+1:v+1])
            for mt in re.finditer('GT',x):
                j=mt.start()
                for h in ends(j):walk([(j,h)],[],'','')
            nxt.cache_clear();ends.cache_clear()
    control=set();anchors=set()
    for row in refs(t):
        x=row['proposed_join']
        for j in range(len(x)-29):control.add(canon(x[j:j+30]))
        seq=geno[row['record']]
        a,b=int(row['start0']),int(row['end0'])
        if row['strand']=='-':seq=rc(seq);a,b=len(seq)-b,len(seq)-a
        for j in range(1,min(30,len(x)+1)):
            if a>=30-j:anchors.add(canon(seq[a-30+j:a]+x[:j]))
            if b+30-j<=len(seq):anchors.add(canon(x[-j:]+seq[b:b+30-j]))
    pos={r['word'] for r in read(src/'eligible-probes.tsv') if r['tag']==t and r['kind']=='join'}
    assert pos<=control
    print(t,'distinct',len(found),'routes',sum(map(len,found.values())),'controls',len(control),'anchors',len(anchors),flush=True)
    p=d/(t+'-routes.tsv')
    write(p,'word call record start0 end0 strand introns gaps joined left right oriented shifted',[(q,*v) for q,items in found.items() for v in items])
    qry=set(found)|{v[-1] for vs in found.values() for v in vs}|pos
    write(d/(t+'-known.tsv'),'word kind',[(q,'positive' if q in pos else 'known') for q in sorted(anchors|control)])
    genqry.update(qry)
write(d/'calls.tsv','species method rank record start0 end0 gap_bp nearest outside far',alls)
(d/'combined.txt').write_text(''.join(w+'\n' for w in sorted(genqry)))
print(len(genqry))
