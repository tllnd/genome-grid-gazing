"""Independent SAG 216-7 exon annotations at the five direct hits to 924."""
from common import *
def run():
    tag='GCA_040182555.1'
    spans=defaultdict(list)
    for line in gzip.open(next(refs.glob(tag+'*genomic.gff.gz')),'rt'):
        if line.startswith('#'):continue
        k,_,kind,a,b,_,ori,_,attr=line.rstrip().split('\t')
        if kind!='exon':continue
        d=dict(x.split('=',1) for x in attr.split(';') if '=' in x)
        spans[k,d['Parent'],d.get('locus_tag','.'),ori].append((int(a)-1,int(b)))
    calls=[]
    for h in load(out/'context-924.tsv'):
        if h['assembly']!=tag:continue
        a,b=int(h['start0']),int(h['end0'])
        intron=set();exon=set()
        for (k,tx,l,o),blocks in spans.items():
            if k!=h['id']:continue
            blocks.sort()
            if any(x<b and y>a for x,y in blocks):exon.add(l)
            if any(x<=a and b<=y for (_,x),(y,_) in zip(blocks,blocks[1:])):intron.add(l)
        calls.append(dict(id=h['id'],start0=a,end0=b,strand=h['strand'],intronic=','.join(sorted(intron)) or '.',exonic=','.join(sorted(exon)) or '.'))
    save('strain-924',calls)
if __name__=='__main__':run()
