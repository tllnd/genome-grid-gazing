from base import *
from sklearn.metrics import average_precision_score as ap,roc_auc_score as auc
from scipy.stats import rankdata
verify(d/'predictions.lock');verify(d/'protocol.lock')
o=d/'fit';r=d/'results'
pred=np.load(o/'pred119.npz');meta=np.load(o/'meta.npy');te=meta[:,2]==0
assert np.array_equal(meta[te],pred['meta'])
seq=np.load(o/'seq.npy')[te]
test=meta[te]
def p100(y,s):
 k=min(100,len(y));threshold=np.partition(s,len(s)-k)[-k]
 hi=s>threshold
 return (y[hi].sum()+(k-hi.sum())*y[s==threshold].mean())/k
def groupauc(y,s,bins):
 u=[];p=np.r_[0,1+np.flatnonzero(np.diff(bins)),len(y)]
 for a,b in zip(p,p[1:]):
  case=y[a:b];n=int(case.sum());m=len(case)-n
  if min(n,m)>0:
   w=rankdata(s[a:b])[case].sum()-n*(n+1)/2
   u.append(w/(n*m))
 return len(u),np.mean(u)
def boot(y,s,sid,n=1000):
 # Paired nonparametric bootstrap. Identical seed by method means identical resampled chromosomes.
 groups,inv=np.unique(sid,return_inverse=True)
 m=len(groups);rng=np.random.default_rng(20261220)
 idx=np.argsort(-s);labels=y[idx];rep=inv[idx];ends=np.r_[np.flatnonzero(np.diff(s[idx])),len(y)-1]
 def estimate(counts):
  wt=counts[rep];hits=np.cumsum(wt*labels)[ends];den=np.cumsum(wt)[ends]
  return np.sum(np.diff(hits,prepend=0)*hits/np.maximum(1,den))/hits[-1] if hits[-1] else np.nan
 assert abs(estimate(np.ones(m))-ap(y,s))<1e-8
 return np.array([estimate(np.bincount(rng.integers(0,m,size=m),minlength=m)) for _ in range(n)])
results=[];effects=[];coverage=[];known=[]
for assay in ('EM','BS'):
 a=np.load(o/(assay+'_sealed.npy'))[te]
 mask=a[:,1]>=5
 y=(a[mask,0]*2>=a[mask,1]);m=a[mask,0].astype(float);n=a[mask,1].astype(float)
 sid=test[mask,0];bins=test[mask,4]
 x=seq[mask];motif=(x[:,75-9]==3)|(x[:,75-10]==3)
 coverage.append([assay,len(a),len(y),int(y.sum()),len(set(sid)),len(set(bins)),y.mean(),motif.mean(),m[motif].sum()/m.sum(),y[motif].mean(),y[~motif].mean()])
 scores={k:pred[k][mask].astype(float) for k in pred.files if k!='meta'}
 scores['publishedOR']=motif.astype(float)
 pairs=[('echo28Position','dryPosition'),('echo28Position','DNAPosition'),('echo75Position','dryPosition'),('echo28Graph','dryGraph'),('echo75Graph','dryGraph'),('echo28FT','dryFT'),('echo75FT','dryFT'),('selected','publishedOR'),('selected','twoBase')]
 comp={k for pair in pairs for k in pair};bts={}
 for key,v in scores.items():
  eligible,within=groupauc(y,v,bins)
  results.append([assay,key,ap(y,v),auc(y,v),p100(y,v),eligible,within])
  if key in comp:bts[key]=boot(y,v,sid)
 for first,ref in pairs:
  dif=bts[first]-bts[ref]
  effects.append([assay,first,ref,ap(y,scores[first])-ap(y,scores[ref]),*np.nanquantile(dif,[.025,.975]),int(np.isfinite(dif).sum())])
 print(assay,coverage[-1],flush=True)
save(r/'methyl.tsv','assay method AP AUROC p100 mixed_bins meanWithinBinAUC',results)
save(r/'differences.tsv','assay method baseline delta_AP low high valid_bootstraps',effects)
save(r/'coverage.tsv','assay candidates measured positive contigs bins prevalence motif_site_fraction motif_methylated_call_fraction positive_given_motif positive_no_motif',coverage)
