"""Offline preflight. Reads file metadata, control manifests and indexes. Never scores DNA."""
import csv
import gzip
import struct
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from stage import DATA, HERE, ROOT, digest, rows, one
from index_refs import check, partition, prepare

def table(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def main():
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        checksum,path=line.split('  ',1)
        check(digest(ROOT/path,'sha256')==checksum,'Lock mismatch '+path)
    gg={t['gg']:t for t in rows('targets.tsv')}
    groups={'development':{'1','153','186','152'},'holdout':{'119','113','60'},'reserve':{'92'}}
    for tier,expected in groups.items():
        check({k for k,t in gg.items() if t['tier']==tier}==expected,tier)
    files=list(rows('compact.tsv'))
    check(len(files)==len(set(r['path'] for r in files))==61,'compact manifest')
    for r in files:
        check(r['tier']==gg[r['gg']]['tier'],'wrong task tier')
        one(r,False)
    reads=list(rows('reads.tsv'))
    byrun=defaultdict(list)
    for r in reads:
        check(r['tier']==gg[r['gg']]['tier'] and r['run'] in r['url'],'wrong run')
        byrun[r['run']].append(r)
    check(len(byrun)==99 and len({r['url'] for r in reads})==len(reads)==196,'read manifest')
    for run,parts in byrun.items():
        check([int(r['file_number']) for r in parts]==([1,2] if parts[0]['layout']=='PAIRED' else [1]),run)
    chroms=list(rows('population.tsv'))
    check([r['chrom'] for r in chroms]==[f'chr{i}' for i in range(1,23)],'autosomes')
    for r in chroms:
        with gzip.open(DATA/r['local_index']) as f:
            check(f.read(4)==b'TBI\1','TBI format')
            fields=struct.unpack('<8i',f.read(32))
            check(fields[0:2]==(1,2) and f.read(fields[-1])==r['chrom'].encode()+b'\0',r['chrom'])
    with zipfile.ZipFile(DATA/'evidence/development/152/Palsson-v1.zip') as z:
        n=next(i for i in z.namelist() if i.endswith('/data/DNMs/dnms.tsv'))
        with z.open(n) as f:
            check(b'GRCh38' in b''.join(f.readline() for _ in range(10)), 'human build')
    maps={Path(r['path']).name.split('_')[0]:DATA/r['path'] for r in files if r['kind']=='methylation'}
    check(len(maps)==13 and set(maps)=={r['geo_sample'] for r in reads if r['gg']=='119'},'GEO linkage')
    for key,t in gg.items():
        ref=DATA/'indexed'/t['tier']/key/'reference.fa.gz'
        if key!='152':
            check(ref.is_file(), 'Build missing index with index_refs.py')
        seq=prepare(t)
        split=table(DATA/'splits'/f'{key}.tsv')
        check([tuple(r.values()) for r in split]==[tuple(map(str,r)) for r in partition(key,seq)],'partition '+key)
        if key=='119':
            # Inspect only the format and coordinate namespace of the first row.
            for gsm,file in maps.items():
                with gzip.open(file) as f:
                    cols=f.readline().split(b'\t')
                    check(len(cols)==8 and cols[0].decode() in seq,'map header '+gsm)
        if key=='1':
            labels=table(ROOT/'local-data/conjectures/stage01/E/labels.tsv')
            old=table(HERE.parent/'holdout/epistylis.tsv')
            rna=table(ROOT/'local-data/conjectures/stage01/E/RNA.tsv')
            check(len(labels)==len(old)==len(rna)==248,'existing E labels')
            for i,(l,a,b) in enumerate(zip(labels,old,rna)):
                check(all(l[k]==v for k,v in a.items()) and b['label']==str(i) and l['family']==b['family'],'E joins')
        load=Counter()
        for r in split:
            load[r['fold']]+=int(r['bases'])
        print('GG',key,t['tier'],len(seq),'sequences',sum(seq.values()),'bp',
              [round(100*load[f]/sum(seq.values()),1) for f in sorted(load)])
    print('PASS: compact inputs, cached labels, manifests, assembly partitions and indexes.')
    print('Remote only, GiB: FASTQ %.3f / gnomAD VCF %.3f' % (sum(int(r['bytes']) for r in reads)/2**30,
           sum(int(r['compressed_bytes']) for r in chroms)/2**30))
    print('No training, scoring, read alignments, variant calls or holdout evaluation.')
if __name__=='__main__':
    main()
