"""Independent checks of matched panels and genome ranking outputs."""
import collections,csv,hashlib,sys
from pathlib import Path
root=Path(__file__).resolve().parent
out=Path(sys.argv[1])
def rows(name,d=out):
    with open(d/(name+'.tsv')) as f:return list(csv.DictReader(f,delimiter='\t'))
for name,h in [('panel','e9029c848cfc413fe3ce54ac2154a1180f1aa84f3e59d3930fe7f591c4c1a7b0'),
               ('loci','4d5feebbd29af539ef257192a2200e32b32d76c2655473869346b5616a2d8def')]:
    assert hashlib.sha256((root/(name+'.tsv')).read_bytes()).hexdigest()==h
settings=rows('settings')
assert len(settings)==len(set(x['method'] for x in settings))==117
panel=rows('panel',root)
cases={r['family']:r for r in panel if r['role']=='case'}
assert len(cases)==109
ctrl=set()
for r in panel:
    if r['role']=='case':continue
    k=r['id'],r['start']
    assert k not in ctrl
    ctrl.add(k)
    assert abs(int(r['gcCount'])-int(cases[r['family']]['gcCount']))<=5
    if r['role']=='hard':
        assert abs(float(r['storedDNA'])-float(cases[r['family']]['storedDNA']))<=.002
assert {r['id'] for r in panel if r['split']=='dev'}.isdisjoint({r['id'] for r in panel if r['split']=='test'})
selection={r['method']:r for r in rows('test_summary') if r['panel']=='intron'}
assert abs(float(selection['slope_5']['win'])-.8966836734693877)<1e-9
assert selection['audio_graph_22']['first']=='36'
for r in rows('sensitivity'):
    if r['echoes']=='10' and r['feedback']=='0.28' and r['panel']=='intron' and r['split']=='test':
        assert abs(float(r['win'])-float(selection[{'DFT':'original','graph22':'audio_graph_22'}[r['method']]]['win']))<1e-12
print('PASS. Matched panels and settings.')
if sys.argv[2]=='panel':sys.exit(0)
loci=rows('loci',root)
total=0
for prefix in ['','extra_','audit_']:
    calls=rows(prefix+'ranks')
    for summary in rows(prefix+'genome'):
        m=summary['method']
        subset=[r for r in calls if r['method']==m]
        count=collections.Counter()
        seen=set()
        occupied=collections.defaultdict(list)
        assert len(subset)==100
        for i,r in enumerate(subset):
            k,a,b=r['id'],int(r['start']),int(r['end'])
            assert all(a>=end+1000 or start>=b+1000 for start,end in occupied[k])
            occupied[k].append((a,b))
            mid=(a+b)//2
            candidates=[]
            for x in loci:
                if x['id']!=k or x['label'] in seen:continue
                left,right=int(x['start']),int(x['end'])
                if left-128<=mid<right+128:
                    d=max(0,left-mid,mid-right+1)
                    candidates.append((d,abs((right+left-1)/2-mid),int(x['label']),x))
            if candidates:
                x=min(candidates)[-1]
                seen.add(x['label']);count[x['family']]+=1
            assert int(r['rank'])==i+1
        assert (len(seen),len(count),max(count.values(),default=0))==tuple(int(summary[h]) for h in ['hits','families','largest'])
        total+=len(subset)
assert total==1700
print('PASS. All',total,'calls have the expected budget, spacing, locus and family counts.')
