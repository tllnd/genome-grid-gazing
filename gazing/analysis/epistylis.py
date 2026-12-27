"""Rebuild the E-045 panel using public assembly, GFF3 and two mate-1 prefixes.
Only derived measurements are written. Input checksums must match the manifest.
"""
import argparse
import csv
import gzip
import hashlib
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# Fingerprint of the 66 nt shown 5' to 3' in Yoon et al., Supplementary Fig. 9g.
PANEL = '9fdc92ad8a9b2862c62d4727fb336a6f6b8aead019bb030d4e650c5138151108'
CONTIG = 'tig00000571'
RUNS = ['SRR38064071', 'SRR6486645']
LO, HI = 4051, 5262  # zero-based, half-open on the stored strand
LENGTHS = [27,21] + [20]*54  # saved parser path in transcript order


def rev(x):
    return x.translate(str.maketrans('ATCG','TAGC'))[::-1]


def load_fasta(path):
    with path.open() as f:
        return {s.splitlines()[0].split()[0]: ''.join(s.splitlines()[1:]).upper()
                for s in f.read().split('>') if s.strip()}


def exons(seq, gff):
    dna = rev(seq[LO:HI])
    intervals, pieces, i = [], [], 0
    for j, length in enumerate(LENGTHS):
        assert dna[i:i+2]=='GT' and dna[i+length-2:i+length]=='AG'
        i += length
        if j < len(LENGTHS)-1:
            end = i+2-j%2
            intervals.append((HI-end,HI-i))
            pieces.append(dna[i:end])
            i = end
    assert i==len(dna)==1211
    observed=[]
    with gff.open() as f:
        for line in f:
            a=line.rstrip().split('\t')
            if (len(a)==9 and a[0]==CONTIG and a[2]=='exon' and a[6]=='-'
                    and 'Parent=mRNA:tig00000571g0043951;' in a[8]):
                observed.append((int(a[3])-1,int(a[4])))
    assert sorted(observed,reverse=True)[1:-1]==intervals
    return pieces


def records(path):
    # Intentional byte-range samples. Only complete four-line records are used.
    with gzip.open(path,'rb') as f:
        try:
            for h,s,plus,q in zip(f,f,f,f):
                assert h.startswith(b'@') and plus.startswith(b'+')
                if len(s.strip())==len(q.strip()):
                    yield h.split()[0][1:], s.strip()
        except EOFError:
            pass


def examine(path, pieces):
    join=''.join(pieces)
    # Each 20-exon query spans 30 bases. All 36 passed the original genome,
    # multi-owner and shuffled-control exclusions in the full study.
    starts=[sum(map(len,pieces[:i])) for i in range(len(pieces)-19)]
    probes={join[i:i+30]:i for i in starts}
    assert len(probes)==36 and len(join)==83
    assert all(any(seed in word for seed in [join[i:i+14] for i in range(0,70,14)]) for word in probes)
    seeds=[join[i:i+14] for i in range(0,70,14)]
    seeds=[x.encode() for s in seeds for x in (s,rev(s))]
    by=defaultdict(dict)
    n=0
    for rid,read in records(path):
        n+=1
        if not any(seed in read for seed in seeds):
            continue
        s=read.decode()
        for oriented in (s,rev(s)):
            for word,i in probes.items():
                if word in oriented:
                    by[i][rid]=s
    depth=defaultdict(set)
    pool={}
    for i,ids in by.items():
        if len(set(ids.values()))>=2:
            pool.update(ids)
            for j in range(i,i+30):
                depth[j].update(ids)
    full={k:s for k,s in pool.items() if join in s or rev(join) in s}
    return n, len(pool), list(full.values()), [len(depth[i]) for i in range(83)]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=ROOT/'work')
    ap.add_argument('--out',type=Path,default=ROOT/'work'/'e045.tsv')
    args=ap.parse_args()
    with (ROOT/'references'/'example-inputs.tsv').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['study']!='epistylis': continue
            path=args.inputs/row['name']
            if hashlib.sha256(path.read_bytes()).hexdigest()!=row['sha256']:
                raise ValueError('Input checksum mismatch '+str(path))
    ref=load_fasta(args.inputs/'Epistylis_hentscheli_genome.fasta')
    fragment=rev(ref[CONTIG][5146:5212])
    assert hashlib.sha256(fragment.encode()).hexdigest()==PANEL
    assert sum(seq.count(query) for seq in ref.values() for query in (fragment,rev(fragment)))==1
    pieces=exons(ref[CONTIG],args.inputs/'Epistylis_hentschel_genome.gff3')
    assert [len(s) for s in pieces]==[2,1]*27+[2]
    join=''.join(pieces)
    assert not any(join in seq or rev(join) in seq for seq in ref.values())
    rows=[]
    all_full=[]
    for run,expected in zip(RUNS,[(455936,68,15),(811223,5,1)]):
        n,hits,full,depth=examine(args.inputs/(run+'.fastq.prefix'),pieces)
        print(run,n,hits,len(full),min(depth),max(depth))
        assert (n,hits,len(full))==expected
        rows.append([run,n,hits,len(full),len(set(full)),','.join(map(str,depth))])
        all_full.extend(full)
    assert len(set(all_full))==15
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['run','records','supporting_ids','full_ids','full_sequences','probe_depth_1_to_83'])
        w.writerows(rows)
    print('Confirmed unique Fig. 9g segment, all 55 internal exons, 83 nt and 16 full read IDs.')


if __name__=='__main__':
    main()
