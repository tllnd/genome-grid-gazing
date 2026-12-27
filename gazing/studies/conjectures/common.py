"""All tabular data use 0-based half-open coordinates, genomic orientation."""
import os, sys, math, hashlib, statistics as st, csv, json, gzip, random, re, struct, collections
from pathlib import Path
src=Path(__file__).resolve().parent
root=Path(os.environ['ROOT'])
inp=Path(os.environ['INPUT'])
def rng(label):
    return random.Random(int(hashlib.sha256(('84931/'+label).encode()).hexdigest(),16))
def tab(f):
    with open(f) as handle: return list(csv.DictReader(handle,delimiter='\t'))
def put(f,names,rows):
    with open(f,'w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(names.split())
        w.writerows(rows)
def rc(seq):
    return seq.translate(str.maketrans("ACTG","TGAC"))[::-1]
def fa(tag):
    file=next(inp.glob(dict(P='GCF_000163055*.fna.gz',S='GCA_045613865*.fna.gz',E='Epistylis*.fasta')[tag]))
    with (gzip.open if file.suffix=='.gz' else open)(file,'rt') as fp:
        records={r.split('\n',1)[0].split()[0]:''.join(r.split('\n')[1:]).upper() for r in fp.read().split('>')[1:]}
    if (root/tag/'records.tsv').exists():
        assert [(k,len(v)) for k,v in records.items()]==[(r['id'],int(r['length'])) for r in tab(root/tag/'records.tsv')]
    return records
def q(a,f):
    b=sorted(a)
    return b[round((len(b)-1)*f)] if b else 'NA'
def ci(v,seed):
    if len(v)<3:return ['NA']*2
    g=rng(seed);b=sorted(st.fmean(g.choices(v,k=len(v))) for i in range(2000))
    return [b[50],b[1949]]
def groups(iv,gap=0):
    out=[]
    for a,b in sorted(iv):
        if out and a<=out[-1][1]+gap: out[-1][1]=max(out[-1][1],b)
        else:out.append([a,b])
    return out
