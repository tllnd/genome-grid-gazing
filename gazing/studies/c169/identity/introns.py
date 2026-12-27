"""Local genomic controls and host homology for the short repeat near 924."""
from common import *
from bisect import bisect_right
from random import Random
from itertools import combinations
from proteins import entropy
def analyze():
    g=c169()
    annotations=defaultdict(list)
    exons=defaultdict(list)
    for t in load(base/'tracks.tsv'):
        if t['track']=='exon':exons[t['id']].append((int(t['start0']),int(t['end0'])))
        if t['track']=='intron':annotations[t['id']].append((int(t['start0']),int(t['end0']),t['label']))
    for k,v in annotations.items():
        v.sort()
    # Prefix max makes containment queries valid under overlapping gene models.
    prefix={}
    for k,v in annotations.items():
        starts=[];ends=[];high=0
        for x,y,l in v:
            starts.append(x); high=max(high,y); ends.append(high)
        prefix[k]=(starts,ends)
    def within(k,a,b):
        s,e=prefix[k];i=bisect_right(s,a)
        return int(i>0 and e[i-1]>=b)
    edges={}
    for k,v in exons.items():
        starts=[];ends=[];high=0
        for x,y in sorted(v):
            starts.append(x); high=max(high,y); ends.append(high)
        edges[k]=(starts,ends)
    def nonexon(k,a,b):
        s,e=edges[k];i=bisect_right(s,b-1)
        return i==0 or e[i-1]<=a
    def gc(s):return (s.count('G')+s.count('C'))/len(s)
    rng=Random(924)
    primary={(h['id'],h['start0']) for h in load(out/'context-924.tsv') if h['assembly']=='C169'}
    sites=[];draws=[];filtered=[]
    for r in load(out/'pooled-924-C169.tsv'):
        k=r['id'];a,b=int(r['start0']),int(r['end0'])
        inside=[(x,y,l) for x,y,l in annotations[k] if x<=a and b<=y]
        is_primary=int((k,str(a)) in primary)
        gene=inside[0][2] if inside else '.'
        s=g[k]; target=gc(s[a:b])
        draws_i=[];noncoding=[]
        for trial in range(500000):
            x=rng.randrange(0,len(s)-(b-a)+1);y=x+(b-a)
            if x<b+1000 and y>a-1000:continue
            if abs(gc(s[x:y])-target)>.02:continue
            if len(draws_i)<10000:draws_i.append(within(k,x,y))
            if nonexon(k,x,y):noncoding.append(within(k,x,y))
            if len(noncoding)==10000:break
        assert len(draws_i)==len(noncoding)==10000
        filtered.append(noncoding)
        sites.append(dict(id=k,start0=a,end0=b,strand=r['strand'],primary=is_primary,intron=gene,
                          edge_bp=min([min(a-x,y-b) for x,y,l in inside],default='.'),
                          gc=target,expected_intron=statistics.mean(draws_i),expected_nonexon=statistics.mean(noncoding)))
        draws.append(draws_i)
    save('introns-924',sites)
    simulations=[dict(draw=j+1,primary=sum(n*r['primary'] for n,r in zip(sim,sites)),pooled=sum(sim)) for j,sim in enumerate(zip(*draws))]
    for row,sim in zip(simulations,zip(*filtered)):
        row['primary_nonexon']=sum(n*r['primary'] for n,r in zip(sim,sites))
        row['pooled_nonexon']=sum(sim)
        row['reduced_nonexon']=sum(n for n,r in zip(sim,sites) if r['start0'] not in (206495,2675872))
    save('intron-controls-924',simulations)
    for label in ['primary','pooled','primary_nonexon','pooled_nonexon','reduced_nonexon']:
        z=sorted(s[label] for s in simulations)
        obs=sum(r['intron']!='.' and (not label.startswith('primary') or r['primary']) and (label!='reduced_nonexon' or r['start0'] not in (206495,2675872)) for r in sites)
        print(label,obs,statistics.mean(z),z[249],z[9749],sum(x>=obs for x in z))
    keys={row['intron'] for row in sites if row['intron']!='.'}
    with gzip.open(next(refs.glob('GCF*feature_table.txt.gz')),'rt') as f:
        lookup={r['product_accession']:r['locus_tag'] for r in csv.DictReader(f,delimiter='\t') if r['# feature']=='CDS' and r['locus_tag'] in keys}
    proteins={lookup[k]:(k,s) for k,s in fasta(next(refs.glob('GCF*protein.faa.gz'))) if k in lookup}
    assert set(proteins)==keys
    def words(s):
        return {s[i:i+10] for i in range(len(s)-9) if entropy(s[i:i+10])>=2.5}
    sets={k:words(s) for k,(acc,s) in proteins.items()}
    pairs=[dict(gene1=k,product1=proteins[k][0],gene2=l,product2=proteins[l][0],shared_10aa=len(sets[k]&sets[l])) for k,l in combinations(sorted(sets),2)]
    save('host-pairs-924',pairs)
    print('host pairs',len(pairs),[p for p in pairs if p['shared_10aa']])
    # Exact local comparison of the 1 kb flanks, independent of repeat orientation.
    ext=[]
    for i,t in enumerate(sites):
        for label,s in [('left',g[t['id']][t['start0']-1000:t['start0']]),('right',g[t['id']][t['end0']:t['end0']+1000])]:
            assert len(s)==1000
            ext.append((str(i)+'_'+label,s))
    write('flanks-924',ext)
    runmap(out/'flanks-924.fa','flanks-924','flanks-924','-k9 -w3 -n 2 -m 18 -s 36 -p 0 -N 1000 -c --eqx -g 350 -r 120 -A 2 -B 3 -O 5,15 -E 2,1')
    from family import passed
    hits=[r for r in paf('flanks-924') if r['query'].split('_')[0]<r['id'].split('_')[0] and passed(r)]
    print('shared flanks',[(r['query'],r['id'],r['match'],r['columns']) for r in hits])
    save('shared-flanks-924',[{k:h[k] for k in ('query','id','q0','q1','start0','end0','strand','match','columns')} for h in hits])
if __name__=='__main__':analyze()
