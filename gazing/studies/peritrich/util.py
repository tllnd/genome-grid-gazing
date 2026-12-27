from pathlib import Path
import csv,sys,os,subprocess as sp,hashlib,json,collections,statistics,random,re
from collections import Counter,defaultdict
here=Path(__file__).resolve().parent
def read(f):
    with open(f) as a:return list(csv.DictReader(a,delimiter='\t'))
def write(f,fields,v):
    with open(f,'w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split());w.writerows(v)
def sha(f):
    with open(f,'rb') as x:return hashlib.file_digest(x,'sha256').hexdigest()
def ref(root,t,kind='dna'):
    r=pairs[t][kind]
    return root/'inputs'/('Z.fa' if r.startswith('GCA') else r+'.contigs.fa.zst')
def records(f):
    p=None
    if f.suffix=='.zst':
        p=sp.Popen(['zstd','-dc',f],stdout=sp.PIPE)
        stream=p.stdout
    else:stream=f.open('rb')
    with stream:
        for head in stream:
            assert head.startswith(b'>')
            s=next(stream).strip().upper()
            assert s and not s.startswith(b'>')
            yield head[1:].split(None,1)[0].decode(),s
    if p:assert p.wait()==0
def rev(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def canon(s):return min(s,rev(s))
pairs={r['tag']:r for r in read(here/'pairs.tsv')}
pairs.update({r['tag']:r for r in read(here/'followup.tsv')})
pairs.update({r['tag']:r for r in read(here/'other.tsv')})
