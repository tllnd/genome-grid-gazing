"""Independent check of the score summaries using the portable data and NumPy only."""
import sys,csv,json,hashlib
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]) if len(sys.argv)>1 else Path('snapshot')
o=d/'results'
def load(path):
 with path.open() as h:return list(csv.DictReader(h,delimiter='\t'))
def average_precision(y,s):
 # Sum precisions at the ends of tie groups, weighted by positive count per group.
 order=np.argsort(-s,kind='stable');v=s[order];cs=y[order].cumsum()
 last=np.flatnonzero(np.r_[v[1:]!=v[:-1],True])
 return np.dot(np.diff(np.r_[0,cs[last]]),cs[last]/(last+1))/cs[-1]
for tag in [92,186]:
 src=d/'blind'/str(tag)
 z=np.load(o/f'windows{tag}.npz');meta=z['meta'];names=json.loads((src/'seq.json').read_text())
 for m in load(o/'ranks.tsv'):
  method=m['method']
  if int(m['gg'])!=tag or method not in z:continue
  center=meta[:,1]+256;sc=z[method]
  mask=(meta[:,0]==names.index(m['contig']))&(center>=int(m['region_start']))&(center<int(m['region_end']))
  assert len(sc)==int(m['all_windows']) and mask.sum()==int(m['eligible_windows'])
  rank=1+(sc>sc[mask].max()).sum()
  assert rank==int(m['raw_rank']), (tag,method,rank)
  if method=='selected':print('Fungal reference',tag,'best selected rank',rank,'of',len(sc))
 rows=load(src/'peaks.tsv')
 for row in load(o/f'near{tag}.tsv'):
  if row['definition']!='primary':continue
  matching=[v['rank'] for v in rows if v['method']==row['method'] and v['contig']==row['contig'] and int(row['start'])<=int(v['start'])+256<int(row['end'])]
  assert (matching or ['-'])[0]==row['center_rank_1k']
pairs=load(d/'blind/pairs119.tsv')
assert len(pairs)==1280
print('GC 9/10 pair ranks',[1+next(i for i,r in enumerate(pairs) if r['pair']=='GC' and int(r['spacing'])==j) for j in (9,10)])
q=np.load(d/'fit/pred119.npz');a=np.load(o/'assays.npz')
assert np.array_equal(q['selected'],q['echo28Position'])
for assay in ['EM','BS']:
 count,depth=a[assay].T;ok=depth>=5;y=(count[ok]*2>=depth[ok])
 row=next(m for m in load(o/'coverage.tsv') if m['assay']==assay)
 assert int(row['measured'])==len(y) and int(row['positive'])==y.sum()
 for m in load(o/'methyl.tsv'):
  if m['assay']!=assay:continue
  key=m['method'];s=a['motif'].astype(float) if key=='publishedOR' else q[key]
  score=average_precision(y,s[ok])
  assert abs(score-float(m['AP']))<1e-10, (assay,key)
  if key in ['DNAPosition','selected']:print(assay,key,len(y),score)
for tag in [1,153]:
 z=np.load(d/f'dev/{tag}/test.npz')
 for row in load(d/f'dev/{tag}/eval.tsv'):
  assert abs(average_precision(z['y'],z[row['method']])-float(row['AP']))<(1e-7 if z[row['method']].dtype==np.float32 else 1e-10)
if (o/'rna-available.tsv').exists():
 raw=[r for r in load(o/'rna-available.tsv') if r['evidence']=='mate1']
 print('Read records, matching records',*[sum(int(r[k]) for r in raw) for k in ['records','matching_records']])
for lock in d.glob('*.lock'):
 for name,expected in json.loads(lock.read_text()).items():
  p=Path(name)
  if p.is_relative_to('local-data/generalization/transfer-v1'):p=d/p.relative_to('local-data/generalization/transfer-v1')
  if p.exists():
   with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected,p
print('Archived ranks, average precisions and available locked files verified.')
