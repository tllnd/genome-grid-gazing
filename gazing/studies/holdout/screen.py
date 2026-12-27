"""Independent spectral implementation and both-strand structural search after ranking."""
import csv, gzip, hashlib, json, subprocess, sys
from pathlib import Path
here=Path(__file__).resolve().parent

def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def read(path):
    return (gzip.open if path.suffix=='.gz' else open)(path,'rt')

def files(root,tag):
    out=root/tag
    assert (out/'blind.sha256').read_text().split()[0]==hashlib.sha256((out/'ranks.tsv').read_bytes()).hexdigest()
    layout=json.loads((out/'layout.json').read_text())
    fa,ann=[root/'input'/r['file'] for r in rows(here/'sources.tsv') if r['tag']==tag]
    for p in [fa,ann]:
        h=hashlib.sha256(p.read_bytes()).hexdigest()
        assert h==next(r['sha256'] for r in rows(here/'sources.tsv') if r['file']==p.name)
        if p==fa: assert h==layout['digest']
    with read(fa) as f:
        seq={r.split('\n',1)[0].split()[0]:''.join(r.split('\n')[1:]).upper() for r in f.read().split('>')[1:]
             if tag!='A' or 'Arabidopsis thaliana chromosome ' in r.split('\n',1)[0]}
    assert len(seq)==layout['records'] and sum(map(len,seq.values()))==layout['bases']
    assert sum(sum(s.count(c) for c in 'TCAG') for s in seq.values())==layout['called']
    return seq,ann,layout

if __name__=='__main__':
    root,tag=Path(sys.argv[1]).resolve(),sys.argv[2]
    seqs,ann,layout=files(root,tag)
    codes=bytes('TCAG'.index(chr(i)) if chr(i) in 'TCAG' else 4 for i in range(256))
    with (root/tag/'scan.log').open('w') as log, subprocess.Popen([root/'scan',root,tag],stdin=subprocess.PIPE,stderr=log) as p:
        for k,s in seqs.items():
            p.stdin.write(f'{k} {len(s)}\n'.encode())
            p.stdin.write(s.encode().translate(codes))
        p.stdin.close()
        assert p.wait()==0
    assert sum(int(r['n']) for r in rows(root/(tag+'-windows.tsv')))==layout['windows']
    print(tag,len(rows(root/(tag+'-paths.tsv'))),'raw paths',max(int(r['maxUnits']) for r in rows(root/(tag+'-spans.tsv'))),'max units')
