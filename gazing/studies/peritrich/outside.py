"""Post hoc checks of the original reference and the six RNA-supported intervals outside same-strand genes."""
from util import *
d=Path(sys.argv[1]);gff=Path(sys.argv[2])
assert sha(gff)=='b0b818b294042b80feb0648be46c106bbfa3026d015442a7f1086720a61c2f0e'
gs=defaultdict(list)
for line in gff.open():
    if not line.strip() or line.startswith('#'):continue
    k,_,typ,a,b,_,s,_,attr=line.rstrip().split('\t')
    if typ=='gene':gs[k,s].append((int(a)-1,int(b),attr.split(';')[0].split(':')[-1]))
seq={k:s.decode() for k,s in records(d/'old/E.fa')}
allseq='N'.join(seq.values())
outrows=[];anchors=defaultdict(list);index={};summ={}
for r in csv.DictReader((d/'ciliate-evidence.csv').open()):
    if not r['key'].startswith('E-'):continue
    k=r['record'];a=int(r['start0']);b=int(r['end0']);s=r['strand']
    def near(direction):
        return min([(max(0,x-b,a-y),gene,x+1,y,int(x<b and y>a)) for x,y,gene in gs[k,direction]],default=(-1,'none',0,0,0))
    same=near(s);opp=near('+' if s=='-' else '-')
    assert same[-1]==int(r['same_strand_gene'])
    if same[-1] or not int(r['RNA_words']):continue
    z=seq[k]
    if s=='-':a,b=len(z)-b,len(z)-a;z=rev(z)
    j=r['proposed_join']
    left=z[max(0,a-20):a];right=z[b:b+20]
    index[r['key']]=(r,same,opp)
    for side,flank,probe in [('left',left,left+j[:10]),('right',right,j[-10:]+right)]:
        if len(flank)!=20:continue
        freq=allseq.count(flank)+allseq.count(rev(flank))
        if freq==1 and probe not in allseq and rev(probe) not in allseq:
            anchors[canon(probe)].append((r['key'],side))
(d/'flanks.txt').write_text(''.join(x+'\n' for x in anchors))
calls=defaultdict(lambda:defaultdict(set))
for run in ['SRR38064071','SRR6486645']:
    with sp.Popen(['zstd','-dc',d/'inputs'/(run+'.contigs.fa.zst')],stdout=sp.PIPE) as p:
        h=sp.run([d/'match',d/'flanks.txt','fa'],stdin=p.stdout,capture_output=True,check=True,text=True)
        assert p.wait()==0
    for line in h.stdout.splitlines():
        q,name,*_=line.split('\t')
        for key,side in anchors[q]:calls[key,side]['assembly'].add(run+'/'+name)
    with (d/'comparison'/('raw_'+run+'.tsv')).open() as fp:
        ids={x[1]:x[4] for x in (v.strip().split('\t') for v in fp)}
    for name,s in ids.items():
        for q,keys in anchors.items():
            if q in s or rev(q) in s:
                for key,side in keys:calls[key,side]['internalRead'].add(run+'/'+name)
for key,(r,same,opp) in index.items():
    sides=','.join(side for v in anchors.values() for label,side in v if label==key)
    data=[key,r['record'],r['start1'],r['end1'],r['strand'],r['family'],r['units'],r['echo_rank'],r['raw_read_IDs'],r['RNA_words'],*same[:4],opp[4],sides]
    for side in ('left','right'):
        for source in ('assembly','internalRead'):data.append(','.join(sorted(calls[key,side][source])))
    outrows.append(data)
write(d/'epistylis-outside.tsv','key record start1 end1 strand family units echoRank rawIDs words gapToGene gene geneStart1 geneEnd1 oppositeOverlap uniqueFlanks leftContig leftInternalRead rightContig rightInternalRead',outrows)
print(len(outrows),len(anchors))
