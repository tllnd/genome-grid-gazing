from pathlib import Path
from collections import defaultdict,Counter
import csv, gzip, hashlib, os, re, statistics, subprocess
base=Path(__file__).resolve().parents[4]/"local-data"/"c169"
out=base/"identity"
refs=out/"ref"
def load(path):
    with path.open() as handle: return list(csv.DictReader(handle,delimiter='\t'))
def save(name,rows):
    rows=list(rows)
    with (out/(name+'.tsv')).open('w') as handle:
        if not rows: return
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
def fasta(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:
        for line in f:
            if line.startswith('>'):
                if 'key' in locals():yield key,''.join(v)
                key=line[1:].split()[0];v=[]
            else:v.append(line.strip().upper())
        yield key,''.join(v)
def write(name,records):
    with (out/(name+'.fa')).open('w') as h:
        for k,s in records:
            h.write('>'+str(k)+'\n'+s+'\n')
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def strand(s,ori):return s if ori=='+' else rc(s)
def c169():return dict(fasta(next((base/'input').glob('*.fa.gz'))))
def seeds():
    return {r['rank']:(r['id'],int(r['start0']),int(r['end0'])) for r in load(base/'candidates.tsv')}
def targets():
    return {'C169':next((base/'input').glob('*.fa.gz')), **{p.name[:15]:p for p in sorted(refs.glob('*genomic.fna.gz'))}}
def runmap(target,query,dest,opts):
    with (out/(dest+'.paf')).open('w') as f,(out/(dest+'.log')).open('w') as log:
        subprocess.run(['minimap2','-t','3',*opts.split(),str(target),str(out/(query+'.fa'))],stdout=f,stderr=log,check=True)
def paf(name):
    with (out/(name+'.paf')).open() as f:
        for line in f:
            v=line.rstrip().split('\t')
            yield dict(query=v[0],qlen=int(v[1]),q0=int(v[2]),q1=int(v[3]),strand=v[4],id=v[5],start0=int(v[7]),end0=int(v[8]),match=int(v[9]),columns=int(v[10]),mapq=int(v[11]),**{s.split(':',2)[0]:s.split(':',2)[2] for s in v[12:]})
