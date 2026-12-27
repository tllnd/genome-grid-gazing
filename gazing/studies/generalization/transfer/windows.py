from base import *
from sklearn.metrics import average_precision_score as ap,roc_auc_score as auc
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import joblib
def features(tag):
 o=d/('dev' if tag in (1,153) else 'blind')/str(tag)
 names=json.loads((o/'seq.json').read_text())
 a=np.memmap(o/'rows.f32',dtype='<f4',mode='r').reshape(-1,670)
 n=2000 if tag==153 else 512
 k=np.ascontiguousarray(a[:,3:23]);scores={};lags={};learn={}
 b=k[:,:4];exp=(b[:,:,None]*b[:,None,:]).reshape(-1,16)
 ratio=k[:,4:]/np.maximum(exp,1e-6)
 ratio[exp<.005]=1.
 scores['mostDepleted']=-ratio.min(axis=1)
 scores['lowComplexity']=(b**2).sum(1)
 learn['mono']=b; learn['pairs']=ratio
 p=np.arange(2,129)
 freq=(b**2).sum(1)[:,None]
 v=a[:,23:150]
 z=(v-freq)*np.sqrt(n-p)
 scores['identity22']=v[:,20]
 scores['identityAuto']=z.max(1);lags['identityAuto']=z.argmax(1)+2
 learn['identity']=z
 for j,key in enumerate(['DNA','dry','echo28','echo75']):
  off=150+130*j
  q=a[:,off:off+127]
  z=(q-(p-1)/(n-1))*((n-1)/np.sqrt(p-1))
  scores[key+'Fixed']=a[:,off+127]
  scores[key+'Auto']=z.max(1)
  lags[key+'Auto']=z.argmax(1)+2
  scores[key+'FT']=a[:,off+128];scores[key+'FT22']=a[:,off+129]
  learn[key]=z
 return names,a[:,:3].astype(int),scores,lags,learn
def locs(names,meta,labels):
 rows=collections.defaultdict(list)
 for i,r in enumerate(labels):rows[r['id']].append((int(r['start']),int(r['end']),i))
 ids=np.full(len(meta),-1)
 for name,items in rows.items():
  if name not in names:continue
  sid=names.index(name);lo,hi=np.searchsorted(meta[:,0],(sid,sid+1));centers=meta[lo:hi,1]+256
  for l,r,i in items:
   x,y=np.searchsorted(centers,(l,r));ids[lo+x:lo+y]=i
 return ids
def peaks(meta,score,cap,rows=None):
 idx=np.arange(len(meta)) if rows is None else np.flatnonzero(rows)
 taken=collections.defaultdict(list);hits=[]
 for i in idx[np.argsort(-score[idx],kind='stable')]:
  seq,a=meta[i,:2]
  if all(abs(a-b)>=1024 for b in taken[seq]):
   taken[seq].append(a);hits.append(i)
   if len(hits)==cap:break
 return np.array(hits)
def calls(names,meta,scores,lags,path):
 result=[]
 for method,s in scores.items():
  for rank,i in enumerate(peaks(meta,s,1000),1):
   sid,x,fold=meta[i]
   result.append([method,rank,names[sid],x,x+512,fold,float(s[i]),int(lags[method][i]) if method in lags else '-'])
 save(path,'method rank contig start end fold score lag',result)
def dev(tag):
 o=d/'dev'/str(tag)
 names,meta,scores,lags,learn=features(tag)
 fold=meta[:,2];tr=fold>=2;va=fold==1;te=fold==0
 if tag==1:
  labs=table(root/'local-data/conjectures/stage01/E/labels.tsv')
  ids=locs(names,meta,labs)
  y=ids>=0
 else:
  r=learn['pairs']
  # No minimum expected-count exceptions in the calibration target when both bases occur.
  y=r[:,2]<.15
  order=np.argsort((r[tr]<.15).mean(axis=0))[::-1]
  save(o/'deficits.tsv','pair fraction_train_below_015 median_train_ratio',[(bases[j//4]+bases[j%4],float((r[tr,j]<.15).mean()),float(np.median(r[tr,j]))) for j in order])
  scores['TAdefinition']=-r[:,2]
 result=[];chosen=[]
 for key,X in learn.items():
  # Class balance and regularization are determined on the development partitions only.
  best=-1;clean=np.ascontiguousarray(X,dtype=np.float64)
  for reg in [.001,.1]:
   clf=make_pipeline(StandardScaler(),LogisticRegression(C=reg,max_iter=350,class_weight='balanced',tol=1e-5))
   clf.fit(clean[tr],y[tr]);sc=clf.decision_function(clean)
   v=ap(y[va],sc[va])
   if v>best:best=v;winner=clf;best_score=sc;sel=reg
  chosen.append((key,sel,best));scores['fit_'+key]=best_score
  joblib.dump(winner,o/(key+'.joblib'))
 save(o/'validation.tsv','features C AP',chosen)
 winner=max(chosen,key=lambda v:v[2])[0]
 scores['selected']=scores['fit_'+winner]
 for method,s in scores.items():
  ix=peaks(meta,s,100,te) if tag==1 else np.where(te)[0][np.argsort(-s[te])[:100]]
  hits=int(y[ix].sum())
  nf=len({labs[ids[i]]['family'] for i in ix if ids[i]>=0}) if tag==1 else '-'
  lag=collections.Counter(lags[method][ix].tolist()).most_common(4) if method in lags else '-'
  result.append([method,int(te.sum()),int(y[te].sum()),float(ap(y[te],s[te])),float(auc(y[te],s[te])),hits,nf,lag])
 save(o/'eval.tsv','method n positives AP AUROC hits100 families100 top_lags',result)
 np.savez_compressed(o/'test.npz',meta=meta[te],y=y[te],**{k:v[te] for k,v in scores.items()})
 if tag==1:calls(names,meta,scores,lags,o/'peaks.tsv')
 print('GG',tag,'selected',winner,'positive counts',[(int(y[w].sum()),int(w.sum())) for w in [tr,va,te]],flush=True)
def transfer(tag):
 verify(d/'protocol.lock')
 o=d/'blind'/str(tag)
 names,meta,scores,lags,learn=features(tag)
 for key,X in learn.items():
  clf=joblib.load(d/'dev/1'/(key+'.joblib'))
  scores['fit_'+key]=clf.decision_function(np.asarray(X,dtype=np.float64))
 winner=max(table(d/'dev/1/validation.tsv'),key=lambda r:float(r['AP']))['features']
 scores['selected']=scores['fit_'+winner]
 calls(names,meta,scores,lags,o/'peaks.tsv')
 np.savez_compressed(o/'pred.npz',meta=meta,**scores)
if __name__=='__main__':
 for tag in map(int,sys.argv[1:]):(dev if tag in [1,153] else transfer)(tag)
