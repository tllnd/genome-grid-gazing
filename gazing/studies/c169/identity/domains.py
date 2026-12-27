"""Map Pfam calls back to actual peak codons. HMMER coordinates are 1-based inclusive."""
from proteins import *
def build():
    g=c169()
    selected={r['rank']:r['augustus_exons'].split(',') for r in load(base/'candidates.tsv')}
    wanted={z for zs in selected.values() for z in zs}
    cds=defaultdict(list)
    for line in gzip.open(next((base/'input').glob('*augustus*')),'rt'):
        k,_,kind,lo,hi,_,ori,phase,info=line.split('\t')
        if kind!='CDS':continue
        tx=re.search(r'transcript_id "([^"]+)"',info)[1]
        if tx.split('.')[0] in wanted:cds[tx].append((k,int(lo)-1,int(hi),ori,int(phase)))
    proteins={}
    spans=[]
    for tx,exons in cds.items():
        ori=exons[0][3]
        blocks=sorted(exons,reverse=ori=='-')
        seq='';positions=[]
        for k,x,y,o,phase in blocks:
            assert o==ori
            if seq:assert (3-len(seq)%3)%3==phase
            seq+=strand(g[k][x:y],ori)
            positions.extend(range(x,y) if ori=='+' else range(y-1,x-1,-1))
            if len(seq)==y-x:seq=seq[phase:];positions=positions[phase:]
        aa=translate(seq).rstrip('*')
        # Preserve coordinates across one internal stop in the g247.t1 prediction.
        if '*' in aa:
            assert tx=='g247.t1' and aa.count('*')==1
            aa=aa.replace('*','X')
        proteins[tx]=aa
        for rank,(rid,a,b) in seeds().items():
            if rid!=k or tx.split('.')[0] not in selected[rank]:continue
            within=[i for i in range(len(aa)) if all(a<=x<b for x in positions[3*i:3*i+3])]
            if within:spans.append(dict(rank=rank,tx=tx,aa_start0=min(within),aa_end0=max(within)+1))
    # Include independent reference proteins with an exact match to a peak.
    segs=load(out/'peptide-hits.tsv')
    for path in sorted(refs.glob('*protein.faa.gz')):
        for name,seq in fasta(path):
            for r in segs:
                if r['accession']!=name:continue
                x=int(r['target_start0']); y=x+int(r['identical_aa'])
                assert seq[x:y]==r['segment']
                proteins[name]=seq
                d=dict(rank=r['rank'],tx=name,aa_start0=x,aa_end0=y)
                if d not in spans:spans.append(d)
    write('proteins',proteins.items()); save('protein-spans',spans)
    print(len(proteins),'proteins',sum(map(len,proteins.values())),'amino acids',flush=True)
def summarize():
    spans=load(out/'protein-spans.tsv')
    rows=[]
    for l in (out/'pfam.dom').read_text().splitlines():
        if l.startswith('#'):continue
        f=l.split(maxsplit=22)
        for span in spans:
            if span['tx']!=f[0]:continue
            x,y=int(f[17])-1,int(f[18])
            inter=max(0,min(y,int(span['aa_end0']))-max(x,int(span['aa_start0'])))
            rows.append(dict(**span,domain=f[3],pfam=f[4],ali_start0=x,ali_end0=y,overlap_aa=inter,bits=f[13],ievalue=f[12],description=f[22]))
    save('domains',sorted(rows,key=lambda z:(int(z['rank']),-z['overlap_aa'])))
if __name__=='__main__':
    import sys
    if 'parse' in sys.argv:summarize()
    else:build()
