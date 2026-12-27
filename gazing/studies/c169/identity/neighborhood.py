"""Localize blind peaks relative to the SINE core and its independent flanks."""
from family import *
def scan():
    peaks=load(base/'annotated-peaks.tsv')
    rows=[]
    for h in familyhits('C169'):
        for p in peaks:
            if h['id']!=p['id']:continue
            a,b=int(p['start0']),int(p['end0'])
            size=min(b,h['end0'])-max(a,h['start0'])
            if size<=0:continue
            mid=(a+b)//2
            side='inside' if h['start0']<=mid<h['end0'] else ('after' if (mid>=h['end0'])==(h['strand']=='+') else 'before')
            rows.append(dict(method=p['method'],rank=p['rank'],id=p['id'],start0=a,end0=b,period=p['period_bp'],tandem=p['tandem'],clone=h['query'],lo=h['start0'],hi=h['end0'],strand=h['strand'],overlap_bp=size,midpoint=side))
    save('blind-overlaps',rows)
    for method in ['audio','dna']:
        one=[r for r in rows if r['method'].lower()==method]
        print(method,len({r['rank'] for r in one}),len({r['rank'] for r in one if r['tandem']=='TRUE'}),Counter(r['midpoint'] for r in one))
    # Map core-only queries. Exclude any 3' low-complexity tail in anchors.
    ref=dict(fasta(refs/'historical.fa'))
    write('cores',((r['accession'],ref[r['accession']][int(r['t0']):int(r['t1'])]) for r in load(out/'clone-comparison.tsv') if r['region']=='core'))
    opts='-k9 -w3 -f 0.00002 -n 2 -m 18 -s 36 -p 0 -N 10000 -c --eqx -g 350 -r 120 -A 2 -B 3 -O 5,15 -E 2,1'
    data=[]
    for tag in ['C169','GCA_040182555.1']:
        runmap(targets()[tag],'cores',tag+'-cores',opts)
        g=dict(fasta(targets()[tag]))
        for h in nonredundant(r for r in paf(tag+'-cores') if passed(r,100,.8) and r['q0']<=10 and r['q1']>=r['qlen']-10):
            a,b=h['start0'],h['end0']
            seq=g[h['id']]
            if a<150 or b+150>len(seq):continue
            s=strand(seq[a-150:b+150],h['strand'])
            if set(s)-set('ACGT'):continue
            entry=dict(assembly=tag,id=h['id'],start0=a,end0=b,strand=h['strand'],clone=h['query'])
            for side,flank in [('before',s[:150]),('after',s[-150:])]:
                # AT-rich triplet tracts in any cyclic phase, on either strand.
                length=max([0]+[len(m[0])//3 for root in ('AAT','ATA','TAA','ATT','TTA','TAT') for m in re.finditer('(?:'+root+')+',flank)])
                entry[side]=length
            data.append(entry)
        d=[r for r in data if r['assembly']==tag]
        print(tag,len(d),[(n,sum(r['before']>=n for r in d),sum(r['after']>=n for r in d)) for n in (4,5,6,8,10)])
    save('at-triplets',data)
if __name__=='__main__':scan()
