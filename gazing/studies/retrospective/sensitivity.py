"""Exploratory. Paired resampling over whole scaffolds and a shuffle inside four nominated windows."""
from inputs import *
def sensitivity():
 data=np.load(out/'whole-alga.npz');g=data['sequence'];p=data['center0'];y=np.load(out/'tandem.npz')['all']
 ids,gi=np.unique(g,return_inverse=True);n=len(ids)
 rng=np.random.default_rng(20261220);b=rng.multinomial(n,np.ones(n)/n,size=1000)
 b=np.vstack([np.ones(n),b]);rows=[];scores={}
 # AP needs the cumulative counts only at tied score thresholds with a positive.
 for key in data.files[2:]:
  v=data[key];idx=np.argsort(-v);threshold=np.unique(-v[y])
  end=np.searchsorted(-v[idx],threshold,side='right');pos=np.searchsorted(threshold,-v[y])
  total=np.stack([np.cumsum(gi[idx]==i)[end-1] for i in range(n)])
  counts=np.zeros_like(total);np.add.at(counts,(gi[y],pos),1)
  z=b@counts;den=b@total
  scores[key]=(z*z.cumsum(1)/den.clip(min=1)).sum(1)/z.sum(1)
  assert abs(scores[key][0]-ap(y,v))<1.e-8
  rows.extend([[j,key,f] for j,f in enumerate(scores[key])])
 save(out/'resampling.tsv','replicate method AP',rows)
 rows=[]
 for left,right in [('echo28FTmax','DNAFTmax'),('direct28FTmax','echo28FTmax'),('direct28FTmax','DNAFTmax'),('identityAuto','echo28FTmax'),('echo75Auto','DNAAuto')]:
  diff=scores[left]-scores[right]
  rows.append([left,right,diff[0],*np.percentile(diff[1:],[2.5,97.5])])
 save(out/'contrasts.tsv','method reference deltaAP low high',rows)
 tr=[r for r in table(c/'tracks.tsv') if r['track']=='tandem']
 spans=intervals(tr);peaks=table(out/'peaks.tsv');rows=[]
 for k in data.files[2:]:
  seen=set();count=0
  for r in peaks:
   if r['method']!=k:continue
   i=int(r['center0']);near=[(r['sequence'],a,b) for a,b in spans[r['sequence']] if a<=i<b]
   count+=int(bool(near));seen.update(near)
   if int(r['rank']) in [25,100,250,500,750,1000]:rows.append([k,r['rank'],count,len(seen)])
 save(out/'budgets.tsv','method budget hitCenters distinctIntervals',rows)
def disruption():
 hits=[r for r in table(out/'peaks.tsv') if int(r['overlap924'])]
 rng=np.random.default_rng(20261220);f=families()[1];rows=[]
 for k,s in read_fasta(fa):
  x=enc(s)
  for r in hits:
   if r['sequence']!=k:continue
   i=int(r['center0'])
   for l,b in f[k]:
    a=max(l,i-256);q=min(b,i+256)
    if a>=q:continue
    v=np.tile(x[i-267:i+256],(201,1))
    for row in v[1:]:rng.shuffle(row[a-i+267:q-i+267])
    scores=graphZ(encode(v,'f75' if r['method']=='direct75Auto' else 75),128)
    h=scores.max(1);assert abs(h[0]-float(r['score']))<1.e-5
    rows.append([r['method'],r['rank'],k,i,l,b,q-a,int(scores[0].argmax()+2),h[0],np.median(h[1:]),sum(h[1:]>=h[0])])
 save(out/'disruption.tsv','method rank sequence center0 start0 end0 overlap bestLag observed shuffledMedian nAtLeastObservedOf200',rows)
if __name__=='__main__':sensitivity();disruption()
