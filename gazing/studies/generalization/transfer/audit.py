"""Secondary diagnostics of the locked rankings. No refitting."""
from base import *
from windows import features,peaks
from sklearn.metrics import average_precision_score as ap
import joblib
verify(d/'predictions.lock');verify(d/'protocol.lock')
o=d/'results'
locus=next(x for x in table(o/'parser92.tsv') if x['definition']=='primary')
p0=int(locus['start']);p1=int(locus['end'])
sp=np.diff(list(map(int,locus['positions'].split(','))))
out=[];ncr=[];ablation=[]
for tag in (92,186):
 names,meta,scores,lags,learn=features(tag)
 zn=np.load(d/f'blind/{tag}/pred.npz')
 if tag==92:target,left,right=locus['contig'],p0,p1
 else:target,left,right='NC_026504.1',1708374,1713522
 centers=meta[:,1]+256
 mask=(meta[:,0]==names.index(target))&(centers>=left)&(centers<right)
 for key in zn.files:
  if key=='meta':continue
  pred=zn[key]
  best=np.flatnonzero(mask)[np.argmax(pred[mask])]
  ncr.append([tag,key,target,left,right,int(mask.sum()),len(meta),int(meta[best,1]),int((pred>pred[best]).sum()+1),lags[key][best] if key in lags else '-'])
 if tag!=92:continue
 for method in ('identity','DNA','dry','echo28','echo75'):
  est=joblib.load(d/f'dev/1/{method}.joblib')
  scores=zn['fit_'+method];best=int(np.argmax(scores))
  coef=est[-1].coef_[0]
  X=learn[method]
  v=est[0].transform(X[[best]])[0]*coef
  assert abs(v.sum()+est[-1].intercept_[0]-scores[best])<1e-5
  for j in range(len(v)):
   out.append([method,names[meta[best,0]],int(meta[best,1]),j+2,coef[j],v[j]])
  for label,periods in [('full',[]),('remove22',[22]),('remove43',[43]),('remove68',[68]),('remove22_43',[22,43])]:
   modified=scores.copy()
   for p in periods:modified-=(X[:,p-2]-est[0].mean_[p-2])/est[0].scale_[p-2]*coef[p-2]
   rank=int((modified>modified[mask].max()).sum()+1)
   ablation.append([method,label,rank])
save(o/'ranks.tsv','gg method contig region_start region_end eligible_windows all_windows best_start raw_rank winning_lag',ncr)
save(o/'contributions.tsv','model top_contig top_start lag coef top_contribution',out)
save(o/'secondary.tsv','model check best_raw_rank',ablation)
print('spacings',collections.Counter(sp))
for key in ('DNA','echo28','echo75'):
 print(key,[(v[3],round(v[-1],3)) for v in sorted([x for x in out if x[0]==key],key=lambda x:-x[-1])[:6]])
# GG1 counts of independent events rather than windows.
ls=table(root/'local-data/conjectures/stage01/E/labels.tsv')
f=folds(1);ls=[r for r in ls if f[r['id']]==0]
print('GG1 held out loci, families, contigs',len(ls),len(set(r['family'] for r in ls)),len(set(r['id'] for r in ls)))
for tag in [1,153]:
 z=np.load(d/f'dev/{tag}/test.npz')
 print('dev counts',tag,len(z['y']),z['y'].sum())
