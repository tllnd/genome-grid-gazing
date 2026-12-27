"""Regenerate the small regression fixture from the archived C-169 scan."""
import csv, gzip, pathlib, hashlib
base=pathlib.Path("local-data/c169")
f=base/"input/GCF_000258705.1.fa.gz"
assert hashlib.sha256(f.read_bytes()).hexdigest()=="e89f7e7758ad85dcf46552113392716049f1e8bdb2543c81a18a23d592c579e7"
ref={r.split()[0]:''.join(r.split()[1:]).upper() for r in gzip.open(f,'rt').read().split('>')[1:]}
import os
dest=pathlib.Path(os.environ['ROOT'])/'fixture.tsv'
dest.parent.mkdir(exist_ok=True,parents=True)
with gzip.open(base/'windows.tsv.gz','rt') as fp,dest.open('w') as out:
 w=csv.writer(out,delimiter='\t',lineterminator='\n')
 w.writerow(next(fp).strip().split('\t')+['sequence_with_32bp_history'])
 for i,line in enumerate(fp):
    if i%17638!=5000:continue
    r=line.strip().split('\t')
    a,n=map(int,r[1:3])
    assert a>=32 and a%4==0
    w.writerow(r+[ref[r[0]][a-32:a+n]])
