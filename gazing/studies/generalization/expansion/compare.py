from common import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from scipy.fft import dct
from scipy.sparse import csr_matrix
import warnings
from sklearn.exceptions import ConvergenceWarning
warnings.simplefilter('error',ConvergenceWarning)
models=json.loads((d/'results/coefficients.json').read_text())
def kmers(x,k):
 idx=np.zeros((len(x),x.shape[1]-k+1),np.int32)
 for j in range(k):idx=idx*4+x[:,j:j+idx.shape[1]]
 counts=csr_matrix((np.ones(idx.size,np.float64),idx.flatten(),np.arange(len(x)+1,dtype=np.int32)*idx.shape[1]),shape=(len(x),4**k))
 counts.sum_duplicates()
 return counts
def transforms(u):
 v=u.copy();v-=v.mean(1,keepdims=True)
 dc=dct(v,norm='ortho',axis=1)[:,1:,:]
 z=(dc**2).sum(2);yield 'DCT',z/np.maximum(z.sum(1)[:,None],1e-12)
 m,n,k=u.shape
 if n&(n-1):return
 step=1
 while step<n:
  a=v.reshape(m,-1,2,step,k);q=a[:,:,0].copy()
  a[:,:,0]+=a[:,:,1];a[:,:,1]=q-a[:,:,1];step*=2
 z=(v[:,1:]**2).sum(2)
 yield 'Walsh',z/np.maximum(z.sum(1)[:,None],1e-12)
def allfeatures(X,h,tag):
 for ids in np.array_split(np.arange(len(X)),max(1,(len(X)+255)//256)):
  v=X[ids];u=signal(v,h)
  F=spectrum(u)[:,1:];G=graphZ(u,128);fixed=graph(u[:,128:384],22)[:,-1]
  pos=u[:,192:320].reshape(len(v),-1)
  bins=u.reshape(len(u),32,16,4).mean(2).reshape(len(v),-1)
  yield dict(Graph=G,FT=F,Fixed22=fixed,Position=pos,Bins=bins,**dict(transforms(u)))
def merge(X,h,tag):
 buckets=collections.defaultdict(list)
 for packet in allfeatures(X,h,tag):
  for k,v in packet.items():buckets[k].append(v.astype(np.float32))
 return {k:np.concatenate(aa) for k,aa in buckets.items()}
def frozen(X,name):
 z=models['1/'+name]
 return ((X-z['mean'])/z['scale'])@z['weights']+z['intercept']
def pairwin(s):return ((s[::2]>s[1::2])+.5*(s[::2]==s[1::2])).mean()
def run(task):
 ds=np.load(temp/(task+'.npz'));X=ds['X'];fold=ds['fold'];group=ds['group'];y=ds['y'].astype(int)
 assert np.all(y[::2]==1) and np.all(y[1::2]==0) and np.all(group[::2]==group[1::2]) and np.all(fold[::2]==fold[1::2])
 tr=fold>=2;va=fold==1;te=fold==0
 print(task,'pairs',*[int(z.sum()/2) for z in (tr,va,te)],flush=True)
 labels=[];pred={};validation={};params={}
 def fixed(name,s,choose=False):
  val=ap(y[va],s[va].astype(float));pred[name]=np.asarray(s[te],float)
  labels.append([name,'-',val,0])
  if choose:validation[name]=val
 def fit(name,v,sparse=False):
  ss=StandardScaler(with_mean=not sparse)
  train=ss.fit_transform(v[tr].astype(float));test=ss.transform(v[va].astype(float))
  best=-1.
  for c in (.001,.1):
   model=LogisticRegression(alpha=1/c,max_iter=650,tol=1e-5,class_weight='balanced',solver='lbfgs')
   model.fit(train,y[tr]);score=ap(y[va],model.decision_function(test))
   if score>best:best=score;win=model;reg=c
  pred[name]=win.decision_function(ss.transform(v[te].astype(float)))
  labels.append([name,reg,best,int(win.n_iter_[0])]);validation[name]=best
  params[name+'Coef']=win.coef_[0]/ss.scale_
  params[name+'Intercept']=win.intercept_[0]-(0 if sparse else params[name+'Coef']@ss.mean_)
 seq=X[:,11:]
 assert seq.shape[1]==512 and seq.max()<4
 k,idlag=dna(seq,128)
 fit('mono',k[:,:4]);fit('pairs',k)
 fit('GC_CpG',np.stack([(k[:,1]+k[:,3]),k[:,4+1*4+3]],1))
 fit('identity',idlag)
 fixed('identityAuto',idlag.max(1));fixed('identity22',idlag[:,20]);fixed('GG1identity',frozen(idlag,'identity'))
 fit('kmer4',kmers(seq,4),True);fit('core6mer',kmers(seq[:,128:384],6),True)
 fit('spatial3mer',np.column_stack([kmers(seq[:,j:j+64],3).toarray() for j in range(0,512,64)]))
 for h,key in reps:
  features=merge(X,h,task);gr=features['Graph']
  fixed(key+'Auto',gr.max(1));fixed(key+'Fixed22',features.pop('Fixed22'));fixed('GG1'+key,frozen(gr,key))
  fixed(key+'FTmax',features['FT'][:,3:].max(1))
  for name,V in features.items():fit(key+name,V)
  print(task,key,'done',flush=True)
 if 'extra' in ds:
  for i,k in enumerate(ds['names']):fixed(str(k),ds['extra'][:,i])
 chosen=max(validation,key=validation.get);print(task,'selected',chosen,flush=True)
 save(o/(task+'-validation.tsv'),'method C AP iterations',labels)
 np.savez_compressed(o/(task+'-scores.npz'),y=y[te],group=group[te],testrows=np.where(te)[0],chosen=chosen,**pred)
 np.savez_compressed(o/(task+'-coefficients.npz'),**params)
def evaluate(task):
 f=np.load(o/(task+'-scores.npz'));group=f['group'];y=f['y'];selected=str(f['chosen'])
 valid={r['method']:float(r['AP']) for r in table(o/(task+'-validation.tsv'))}
 rows=[]
 for key in valid:
  score=f[key];rows.append([task,key,int(key==selected),valid[key],len(y)//2,*stats(y,score),pairwin(score),float(y[np.argsort(-score,kind='stable')[:100]].mean())])
 save(o/(task+'-metrics.tsv'),'task method selected validationAP testPairs AP AUROC pairWin top100',rows)
 print(task,[(r[1],round(r[5],3),round(r[6],3)) for r in sorted(rows,key=lambda r:-r[5])[:5]],flush=True)
if __name__=='__main__':
 for task in sys.argv[1:]:run(task);evaluate(task)
