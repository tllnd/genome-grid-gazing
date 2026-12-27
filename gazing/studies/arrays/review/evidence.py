"""Intersect previously frozen genomic intervals with external annotations, without altering scoring."""
from pathlib import Path
import csv,gzip,sys,collections,hashlib,json
base=Path('local-data/arrays')
out=base/'review'
inp=out/'input'
def rows(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def save(name,t):
    with open(out/(name+'.tsv'),'w') as f:
        w=csv.DictWriter(f,list(t[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(t)
def uniq(v):return ','.join(sorted(set(v))) or '-'
H=rows(base/'human-motifs.tsv')
idx=collections.defaultdict(list)
for i,r in enumerate(H):
    idx[r['id']].append((int(r['start']),int(r['end']),i,r['strand']))
def use(c,a,b):
    for x,y,i,d in idx[c]:
        if x<b and y>a:yield x,y,i,d
def run():
    sums=[dict(label=r["label"]) for r in H]
    tracks=[]
    for file in ['simpleRepeat','genomicSuperDups']:
        hits=collections.defaultdict(list)
        with gzip.open(inp/(file+'.txt.gz'),'rt') as f:
            for l in f:
                t=l.split('\t')
                if t[1] not in idx:continue
                a,b=map(int,t[2:4])
                for x,y,i,d in use(t[1],a,b):
                    u,v=max(x,a),min(y,b)
                    hits[i].append((v-u,u,v,t))
                    tracks.append(dict(label=H[i]['label'],source=file,chrom=t[1],start=a,end=b,overlap=v-u,period=t[5] if file=='simpleRepeat' else '-',copies=t[6] if file=='simpleRepeat' else '-',match=t[8] if file=='simpleRepeat' else t[26],other=t[4] if file=='genomicSuperDups' else '-'))
        for i,r in enumerate(sums):
            cov=set()
            for n,u,v,t in hits[i]:cov.update(range(u,v))
            r[file+'Pct']=round(100*len(cov)/(int(H[i]['end'])-int(H[i]['start'])),2)
            if file=='simpleRepeat':
                r['TRFperiods']=uniq(h[3][5] for h in hits[i])
                r['topTRFperiod']=max(hits[i],key=lambda h:(h[0],int(h[3][10])))[3][5] if hits[i] else '-'
    save('repeat-overlap',tracks)
    tx=[]
    for alias,file in [('v50','wgEncodeGencodeCompV50'),('v49','wgEncodeGencodeCompV49'),('RefSeq','ncbiRefSeq')]:
        with gzip.open(inp/(file+'.txt.gz'),'rt') as f:
            for l in f:
                t=l.split('\t')
                if t[2] not in idx:continue
                a,b=int(t[4]),int(t[5])
                for x,y,i,d in use(t[2],a,b):
                    span=list(zip(map(int,t[9].rstrip(',').split(',')),map(int,t[10].rstrip(',').split(','))))
                    assert len(span)==int(t[8])
                    introns=[(l,h) for (_,l),(h,_) in zip(span,span[1:])]
                    inside=[(a,b) for a,b in introns if a<=x and y<=b]
                    tiny=sum(x<=a and b<=y and b-a in (1,2) for a,b in span[1:-1])
                    short=sum(x<=a and b<=y and 18<=b-a<=28 for a,b in introns)
                    exon=sum(max(0,min(y,b)-max(x,a)) for a,b in span)
                    tx.append(dict(label=H[i]["label"],source=alias,transcript=t[1],chr=t[2],gene=t[12],strand=t[3],orientation='same' if d==t[3] else 'opposite',inSingleIntron=int(bool(inside)),exonOverlapBp=exon,internalExons1or2=tiny,introns18to28=short))
        for r in sums:
            data=[v for v in tx if v["label"]==r['label'] and v['source']==alias]
            same=[v for v in data if v['orientation']=='same']
            r[alias+'Same']=uniq(v['gene'] for v in same)
            r[alias+'Opp']=uniq(v['gene'] for v in data if v['orientation']=='opposite')
            r[alias+'Single']=sum(v['inSingleIntron'] for v in same)
            r[alias+'Tiny']=sum(v['internalExons1or2'] for v in same)
            r[alias+'Short']=sum(v['introns18to28'] for v in same)
            r[alias+'Exonic']=sum(v['exonOverlapBp']>0 for v in same)
    save('transcript-overlap',tx)
    save('annotations',sums)
    for r in sums:print(*[r[k] for k in 'label simpleRepeatPct TRFperiods genomicSuperDupsPct v50Same v50Opp v50Single v50Tiny v50Short v50Exonic RefSeqSame RefSeqOpp RefSeqSingle RefSeqTiny RefSeqShort RefSeqExonic'.split()])
if __name__=='__main__':run()
