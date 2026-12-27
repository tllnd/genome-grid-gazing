"""Build random access references without using model code. Run serially from the project."""
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import tempfile
import time
import zipfile
from pathlib import Path
from stage import DATA, HERE, ROOT, MIB, RESERVE, digest, rows

def check(flag, message):
    if not flag:
        raise ValueError(message)

def hg38():
    path=ROOT/'docs/data/hg38'
    manifest=json.loads((path/'index.json').read_bytes())
    seq={c['name']: c['length'] for c in manifest['chromosomes'] if c['name'] in {'chr'+str(i) for i in range(1,23)}}
    check(len(seq)==22,'missing autosomes')
    with zipfile.ZipFile(ROOT/'local-data/hg38-self-host.zip') as z:
        for key,n in seq.items():
            for i in range((n+262143)//262144):
                disk=path/f'{key}-{i}.dna'
                nb=disk.stat().st_size if disk.is_file() else z.getinfo(f'data/hg38/blocks/{key}/{i}.dna').file_size
                check(nb==(min(262144,n-i*262144)+3)//4,f'hg38 incomplete block {key} {i}')
    return seq

def prepare(row):
    gg=row['gg']
    if gg=='152':
        return hg38()
    src=ROOT/row['reference']
    root=DATA/'indexed'/row['tier']/gg
    fasta=root/'reference.fa.gz'
    if not root.exists():
        if shutil.disk_usage(DATA).free < RESERVE + 160*MIB:
            raise RuntimeError('Disk reserve reached')
        root.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root.parent) as work:
            tmp=Path(work)/fasta.name
            with (gzip.open(src,'rb') if src.suffix=='.gz' else src.open('rb')) as read, tmp.open('wb') as out:
                with subprocess.Popen(['bgzip','-@','1','-l','3','-c'],stdin=subprocess.PIPE,stdout=out) as bg:
                    while data:=read.read(1024*1024):
                        bg.stdin.write(data)
                        time.sleep(.035)
                    bg.stdin.close()
                    check(bg.wait()==0,'bgzip failed')
            subprocess.run(['samtools','faidx',str(tmp)],check=True)
            (tmp.parent/'source.sha256').write_text(digest(src,'sha256')+'\n')
            (tmp.parent/'bgzf.sha256').write_text(digest(tmp,'sha256')+'\n')
            Path(work).rename(root)
    check((root/'source.sha256').read_text().strip()==digest(src,'sha256'),f'Stale source {gg}')
    check((root/'bgzf.sha256').read_text().strip()==digest(fasta,'sha256'),f'Stale index {gg}')
    check(Path(str(fasta)+'.gzi').stat().st_size>8,f'missing BGZF index {gg}')
    with open(str(fasta)+'.fai') as f:
        allrows=list(csv.reader(f,delimiter='\t'))
    seq={r[0]:int(r[1]) for r in allrows}
    check(len(allrows)==len(seq) and min(seq.values())>0,f'invalid contigs {gg}')
    if src.name.startswith('GC'):
        rep=DATA/'metadata'/src.name.replace('_genomic.fna.gz','_assembly_report.txt')
        col=6 if src.name.startswith('GCF') else 4
        with rep.open() as f:
            source=[s.rstrip().split('\t') for s in f if not s.startswith('#')]
        sizes={s[col]:int(s[8]) for s in source}
        check(seq==sizes,f'Assembly report mismatch {gg} {len(seq)} {len(sizes)}')
        for r in source:
            if r[7]=='non-nuclear':
                del seq[r[col]]
    return seq

def partition(gg,seq):
    # Keep legacy Epistylis families connected across contigs. No new label files are used.
    parent={k:k for k in seq}
    def root(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    if gg=='1':
        families={}
        for x in rows('../holdout/epistylis.tsv'):
            k=x['id']
            check(0<=int(x['start'])<int(x['end'])<=seq[k], 'invalid prior interval')
            parent[root(k)]=root(families.setdefault(x['family'],k))
    groups={}
    for k,n in seq.items():
        g=root(k)
        groups[g]=groups.get(g,0)+n
    # Two N. agilis scaffolds span most of the genome. Five bins would strand
    # two subsamples at less than 3% each. Set the count from assembly sizes only.
    nf=3 if gg=='113' else 5
    check(len(groups)>=nf,'too few independent groups')
    salt=lambda k:hashlib.sha256(f'generalization-v1/{gg}/{k}'.encode()).digest()
    loads=[0]*nf
    assigned={}
    for g in sorted(groups,key=lambda k:(-groups[k],salt(k))):
        f=min(range(nf),key=lambda j:(loads[j],salt(f'{g}/{j}')))
        assigned[g]=f
        loads[f]+=groups[g]
    check(min(loads)>0 and sum(loads)==sum(seq.values()),'bad fold assignment')
    return [(gg,k,n,root(k),assigned[root(k)]) for k,n in seq.items()]

def main():
    out=DATA/'splits'
    out.mkdir(exist_ok=True)
    for t in rows('targets.tsv'):
        gg=t['gg']
        seq=prepare(t)
        part=partition(gg,seq)
        path=out/f'{gg}.tsv'
        content='gg\tcontig\tbases\tgroup\tfold\n'+''.join('\t'.join(map(str,r))+'\n' for r in part)
        if path.exists():
            check(path.read_text()==content,f'Fold drift for {gg}')
        else:
            with path.open('x') as f:
                f.write(content)
        print(gg,len(seq),sum(seq.values()),digest(path,'sha256'),flush=True)

if __name__=='__main__':
    main()
