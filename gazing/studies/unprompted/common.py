import sys,csv,hashlib,re,os,json,collections,random
from collections import Counter,defaultdict
from pathlib import Path
s=Path(__file__).resolve().parent
d=Path(sys.argv[1]); src=Path(sys.argv[2])
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter=',' if p.suffix=='.csv' else '\t'))
def write(p,fields,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter=',' if p.suffix=='.csv' else '\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
def rc(x):return x.translate(str.maketrans('ACGT','TGCA'))[::-1]
def canon(x):return min(x,rc(x))
def seqs(t):
    with (src/'old'/(t+'.fa')).open() as f:
        return {h[1:].strip().split()[0]:next(f).strip() for h in f}
def refs(t):
    return [r for r in read(src/'ciliate-evidence.csv') if r['key'][0]==t]
def gap(a,b,c,e):return max(0,c-b,a-e)
def old(t):
    for r in read(src/'old'/(t+'-ranking.tsv')):
        if r['method'] in ('feedback75_graph22','dna_graph_22'):
            yield ('echo' if r['method'][0]=='f' else 'direct',int(r['rank']),r['id'],int(r['start']),int(r['end']))
def audit_windows(t):
    labs=defaultdict(list)
    for r in refs(t):labs[r['record']].append((int(r['start0']),int(r['end0']),r['key']))
    for m,i,k,a,b in old(t):
        dist,key=min(((gap(a,b,c,e),key) for c,e,key in labs[k]),default=(10**10,''))
        yield t,m,i,k,a,b,(dist if key else 'NA'),key,int(dist>128),int(dist>=1000)

def lengths(t):
    file=d/(t+'-lengths.tsv')
    if file.exists():return {r['seq']:int(r['bp']) for r in read(file)}
    v={k:len(z) for k,z in seqs(t).items()}
    write(file,'seq bp',list(v.items()))
    return v
