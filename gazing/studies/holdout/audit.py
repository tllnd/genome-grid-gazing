"""Offline check of frozen rankings, retrieval and key diagnostics. No raw assemblies required."""
from screen import here,rows,hashlib,sys,Path,json,csv
from collections import Counter
d=Path(sys.argv[1])
def digest(data):return hashlib.sha256(data).hexdigest()
def line(r):return '\t'.join(r[k] for k in 'method rank id start end score tail'.split())+'\n'
methods={r['method']:r['sha256'] for r in rows(here/'archived.tsv')}
summary=['species method loci families strict strictFamilies largestFamilyHits lociExcludingLargest familiesExcludingLargest'.replace(' ','\t')]
for tag in 'ECFA':
    out=d/tag
    ranked=rows(out/'ranks.tsv')
    assert (out/'blind.sha256').read_text().split()[0]==digest((out/'ranks.tsv').read_bytes())
    assert len(ranked)==800
    if tag=='E':
        for method,expected in methods.items():
            assert digest(''.join(line(r) for r in ranked if r['method']==method).encode())==expected
        print('Epistylis archive verified, 800 of 800 rank, interval, score and tail records.')
    else:
        settings=json.loads((out/'stats.json').read_text())
        assert settings['cpp_agreement']==100
        assert settings['max_units']==max(int(r['maxUnits']) for r in rows(d/(tag+'-spans.tsv')))
        alt=rows(d/(tag+'-calls.tsv'))
        assert len(alt)==100
        for r,s in zip(ranked,alt):
            assert r['method']=='feedback75_graph22' and (r['id'],r['start'],r['rank'])==(s['id'],s['start'],s['rank'])
            assert int(r['end'])-int(r['start'])==int(s['width']) and abs(float(r['score'])-float(s['score']))<1e-7
        print(tag,settings['loci'],'structural targets.',settings['short2']['distinct'],'tiny internal exons. JavaScript and C++ agree.')
        if tag in 'FA':
            assert settings['max_units']==6 and not rows(out/'targets.tsv')
            continue
    labels=rows(here/'epistylis.tsv' if tag=='E' else out/'targets.tsv')
    size=Counter(r['family'] for r in labels)
    largest=size.most_common(1)[0][0]
    print(tag,len(labels),'loci',len(size),'families. Largest',largest,size[largest])
    for method in methods:
        calls=[r for r in ranked if r['method']==method]
        assert len(calls)==100
        def retrieve(pad):
            hits={}
            for r in calls:
                z=(int(r['start'])+int(r['end']))//2
                valid=[]
                for i,t in enumerate(labels):
                    if t['id']!=r['id'] or i in hits:continue
                    a,b=int(t['start']),int(t['end'])
                    delta=max(a-z,z-b+1,0)
                    if delta<=pad:valid.append((delta,abs(2*z-(a+b-1)),i))
                if valid:
                    i=min(valid)[2]
                    hits[i]=int(r['rank'])
            return hits
        h=retrieve(128)
        strict=retrieve(0)
        f=Counter(labels[i]['family'] for i in h)
        sf={labels[i]['family'] for i in strict}
        metrics=[len(h),len(f),len(strict),len(sf),max(f.values(),default=0)]
        if tag=='C':
            report=next(r for r in rows(out/'summary.tsv') if r['method']==method and r['budget']=='100')
            assert metrics==[int(report[k]) for k in 'hits families strict strictFamilies largest'.split()]
            for pad,hits in [(128,h),(0,strict)]:
                assert hits=={int(r['label']):int(r['rank']) for r in rows(out/'matches.tsv') if r['method']==method and int(r['pad'])==pad}
        summary.append('\t'.join(map(str,[tag,method,*metrics,len(h)-f[largest],len(set(f)-{largest})])))
result='\n'.join(summary)+'\n'
if '--write' in sys.argv:(d/'comparison.tsv').write_text(result)
else:assert result==(d/'comparison.tsv').read_text()
print('Retrieval verified.')
