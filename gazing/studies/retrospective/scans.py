"""Extend the fixed human tile test. Evaluate the C-169 window scores against a separate track."""
from inputs import *
def tiles():
 tasks=['PLS','pELS','dELS','CTCF-only']
 oldpack={t:np.load(o/f'{t}-scan.npz') for t in tasks}
 ref=oldpack[tasks[0]];chrom=ref['chrom'];pos=ref['pos']
 if not (out/'tiles.npz').exists():
  from hg import decode
  x=np.empty((len(pos),523),np.uint8)
  for k in np.unique(chrom):
   genome=decode(k);idx=chrom==k;x[idx]=genome[pos[idx,None]+np.arange(-267,256)];del genome
  np.savez_compressed(out/'tiles.npz',X=x)
 x=np.load(out/'tiles.npz')['X'];assert x.max()<4
 rows=[];best={t:{} for t in tasks};sep=1024
 def score(t,key,s):
  pack=oldpack[t];y=pack['y']
  assert np.array_equal(pack['pos'],pos) and np.array_equal(pack['chrom'],chrom)
  if key in pack:np.testing.assert_allclose(pack[key],s,rtol=1e-5,atol=1e-6)
  ix=[]
  for j in np.argsort(-s,kind='stable'):
   if all(chrom[i]!=chrom[j] or abs(pos[i]-pos[j])>=sep for i in ix):ix.append(j)
   if len(ix)==100:break
  rows.append([t,key,len(y),int(y.sum()),*stats(y,s),int(y[ix].sum())])
  best[t][key]=s
 for h,k in reps+extra:
  print(k,flush=True);G=[];F=[];fx=[]
  for block in np.array_split(x,170):
   v=encode(block,h)
   G.append(graphZ(v,128).astype('f'));F.append(spectrum(v)[:,1:].astype('f'));fx.append(graph(v[:,128:384],22)[:,-1])
  G=np.concatenate(G);F=np.concatenate(F)
  for t in tasks:
   cf=np.load((o if (h,k) in reps else out)/f'{t}-coefficients.npz')
   for key,A in [(k+'Graph',G),(k+'FT',F)]:score(t,key,A@cf[key+'Coef']+cf[key+'Intercept'])
   score(t,k+'Auto',G.max(1));score(t,k+'Fixed22',np.concatenate(fx))
 for t in tasks:
  for key in ['wordsAndMotifs','motifMax','kmer4']:score(t,key,oldpack[t][key])
  np.savez_compressed(out/f'{t}-tiles.npz',**best[t])
 save(out/'tiles.tsv','task method n positives AP AUROC top100',rows)
def tandem():
 f=np.load(out/'whole-alga.npz');g=f['sequence'];p=f['center0']
 tr=[r for r in table(c/'tracks.tsv') if r['track']=='tandem']
 rows=[];track=[];top=table(out/'peaks.tsv')
 for name,labels in [('all',tr),('other',[r for r in tr if int(r['label']) not in [21,22,23,42,43,44]])]:
  y=np.zeros(len(g),bool);spans=intervals(labels)
  for k in np.unique(g):
   idx=g==k;y[idx]=mask(int(p[idx].max()+1),spans[k])[p[idx]]
  track.append(y)
  if name=='all':valid=y.copy()
  use=(~valid)|y
  for key in f.files[2:]:
   s=f[key];peaks=collections.defaultdict(list)
   for r in top:
    if r['method']==key:peaks[r['sequence']].append(int(r['center0']))
   n=sum(any(l<=i<r for i in peaks[k]) for k in spans for l,r in spans[k])
   rows.append([name,key,use.sum(),y.sum(),*stats(y[use],s[use]),n])
 save(out/'tandem.tsv','periods method n positives AP AUROC distinctLociTop1000',rows)
 np.savez_compressed(out/'tandem.npz',all=track[0],other=track[1])
if __name__=='__main__':
 if 'tandem' in sys.argv:tandem()
 else:tiles()
