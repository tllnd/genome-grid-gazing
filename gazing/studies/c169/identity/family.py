from common import *
# Retain just one alignment per overlapping target span across eight queries.
# This cutoff measures local similarity, not intact copies or activity.
def nonredundant(rows):
    occupied=defaultdict(list)
    for h in sorted(rows,key=lambda h:-int(h['AS'])):
        a,b=h['start0'],h['end0']
        if all(b<=x or y<=a for x,y in occupied[h['id']]):
            occupied[h['id']].append((a,b))
            yield h

def passed(h,length=80,identity=.75):
    return h['q1']-h['q0']>=length and h['end0']-h['start0']>=length and h['match']/h['columns']>=identity
def familyhits(tag,length=100,identity=.8):
    return list(nonredundant(r for r in paf(tag+'-historical') if passed(r,length,identity)))
def extract(g,r,padding):
    a,b=r['start0'],r['end0']
    return g[r['id']][a-padding:b+padding]
def run():
    clones=dict(fasta(refs/'historical.fa'))
    assert len(clones)==8
    write('historical',clones.items())
    opts='-k9 -w3 -f 0.00002 -n 2 -m 18 -s 36 -p 0 -N 10000 -c --eqx -g 350 -r 120 -A 2 -B 3 -O 5,15 -E 2,1'
    for tag,p in targets().items():
        runmap(p,'historical',tag+'-historical',opts)
        print(tag,len(familyhits(tag)),flush=True)
    g=c169()
    # Include full flanks and demand a long alignment across both sides for
    # any occupied/empty-site comparison in the independent SAG 216-7 assembly.
    loci=[r for r in familyhits('C169') if r['start0']>=1700 and r['end0']+1700<=len(g[r['id']])]
    save('family-windows', [dict(site=i,seqid=r['id'],a=r['start0'],b=r['end0'],clone=r['query'],strand=r['strand']) for i,r in enumerate(loci)])
    write('family-windows',((i,extract(g,r,1700)) for i,r in enumerate(loci)))
    runmap(targets()['GCA_040182555.1'],'family-windows','orthology','-x asm20 -c --eqx -N 3 -p 0.3 -k13 -w6 -s 65 -z 450,200')
if __name__=='__main__':run()
