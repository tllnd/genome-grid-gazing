from base import *
from sklearn.metrics import average_precision_score as ap
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import joblib,gc
def fit():
 verify(d/'dist.lock');verify(d/'protocol.lock')
 o=d/'fit';seq=np.load(o/'seq.npy');meta=np.load(o/'meta.npy');m,n=np.load(o/'train.npy').T
 y=(2*m>=n)&(n>0);f=meta[:,2];tr=(n>=5)&(f>=2);va=(n>=5)&(f==1);te=f==0
 assert n[te].sum()==0
 print('training and validation counts',[(sum(r).item() if hasattr(sum(r),'item') else int(sum(r)),int(y[r].sum())) for r in [tr,va]],flush=True)
 scores={};valid=[]
 def model(name,z):
  top=-1
  X=z[tr].astype(float);V=z[va].astype(float)
  for c in [.001,.1]:
   fit=make_pipeline(StandardScaler(),LogisticRegression(alpha=1/c,class_weight='balanced',max_iter=400,tol=1e-5))
   fit.fit(X,y[tr]);s=fit.decision_function(V);v=ap(y[va],s)
   if v>top:top=v;clf=fit;reg=c
  scores[name]=clf.decision_function(z[te].astype(float))
  joblib.dump(clf,o/(name+'.joblib'))
  valid.append([name,reg,top,clf[-1].n_iter_[0]])
  print('fitted',name,flush=True)
 width=129;order=np.arange(129)!=64;batch=2048
 for h,key in [('dna','DNA'),(0,'dry'),(28,'echo28'),(75,'echo75')]:
  pos=np.empty((len(seq),128*4),np.float32)
  fft=np.empty((len(seq),64),np.float32)
  gr=np.empty((len(seq),31),np.float32)
  for i in range(0,len(seq),batch):
   a=seq[i:i+batch]
   # 140 bases is divisible by 4, so orientation-normalized sites have identical onset phase.
   u=render(a.ravel(),h).reshape(len(a),140,4)[:,11:,:]
   pos[i:i+batch]=u[:,order,:].reshape(len(a),-1)
   fft[i:i+batch]=spectrum(u)[:,1:]
   gr[i:i+batch]=graph(u,32)
  if h=='dna':
   view=pos.reshape(len(seq),128,4)
   model('composition',view.mean(axis=1))
   model('identity',view[:,:,1])
   # Supervised two-offset predictor discovered from the training partition.
   diff=pos[tr&y].mean(0)-pos[tr&~y].mean(0)
   order2=np.argsort(-diff,kind='stable')
   score=pos[:,order2[:2]].sum(1)
   scores['twoBase']=score[te]
   valid.append(['twoBase','-',ap(y[va],score[va]),0])
   save(o/'training_contrasts.tsv','rank offset base contrast',[(j+1,int(np.arange(-64,65)[order][k//4]),bases[k%4],float(diff[k])) for j,k in enumerate(order2)])
   del view
  model(key+'Graph',gr);model(key+'FT',fft);model(key+'Position',pos)
  del pos,fft,gr;gc.collect()
 best=max(valid,key=lambda r:r[2])[0];scores['selected']=scores[best]
 save(o/'validation.tsv','model C AP n_iter',valid)
 np.savez_compressed(o/'pred119.npz',meta=meta[te],**scores)
 print('predictions written',flush=True)
if __name__=='__main__':fit()
