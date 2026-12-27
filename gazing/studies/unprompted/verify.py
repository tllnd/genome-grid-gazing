"""Offline checks for the compact archive. Run at its root."""
from pathlib import Path
from collections import Counter
import csv,hashlib,sys,subprocess as sp,shutil,tempfile
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for l in Path('manifest.sha256').read_text().splitlines():
    x,y=l.split('  ',1);assert digest(y)==x,y
d=Path('results');src=Path('source')
def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter=',' if path.suffix=='.csv' else '\t'))
with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    for file in [*d.glob('?-picks.tsv'),*d.glob('?-lengths.tsv'),d/'fixed.tsv',d/'cross-locked.tsv']:
        shutil.copy(file,tmp)
    for tool in ['cross','summarize','stability']:
        sp.run([sys.executable,Path(__file__).with_name(tool+'.py'),tmp,src],stdout=sp.DEVNULL,check=True)
    for name in ['cross-locked.tsv','cross-check.csv','cross-summary.csv','ranked.csv','survey.csv','votes.csv','periods.csv','resplits.csv']:
        assert digest(tmp/name)==digest(d/name),name
print('Verified eight reconstructed rank and split tables.')
C=d/'case';seq=(C/'reference.fa').read_text().splitlines()[1]
def ref(a,b):return seq[a-6501:b-6500]
introns=table(C/'predicted.tsv');assert len(introns)==9
for row in introns:
    a,b=int(row['start1']),int(row['end1']);x=ref(a,b)
    assert x.startswith('GT') and x.endswith('AG') and 18<=len(x)<=28
for i,(x,y) in enumerate(zip(introns,introns[1:])):
    gap=ref(int(x['end1'])+1,int(y['start1'])-1)
    assert gap==x['next_segment'] and len(gap)==1+i%2
with (d/'EA079.fa').open() as f:ts={h.split()[0][1:]:next(f).strip().translate(str.maketrans('ACGT','TGCA'))[::-1] for h in f}
for r in table(C/'contigs.tsv'):
    ids=[tuple(map(int,w.split('-'))) for w in r['reference_blocks_1based'].split(',')]
    z=''.join(ref(*v) for v in ids)
    assert z==r['joined']==ts[r['source']][int(r['first1_oriented'])-1:int(r['last1_oriented'])]
    for (_,a),(b,_) in zip(ids,ids[1:]):
        g=ref(a+1,b-1)
        assert g.startswith('GT') and g.endswith('AG')
print('Verified both assembled RNA paths and the nine-interval sequence.')
dec=Counter((r['species'],r['method']) for r in table(d/'outside.csv') if int(r['outside']))
assert [dec[k,m] for k in 'EC' for m in ('echo','direct')]==[19,70,73,96]
print('Verified exclusions. Read counts and anchor uniqueness require the large source inputs for a fresh search.')
