from common import *
import subprocess as sp
from compare import kmers
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
z=(dat/'jaspar.txt').read_text().strip().splitlines()
mot=[];rows=[]
for i in range(0,len(z),5):
 mid,name=z[i][1:].split()[:2]
 m=np.array([[float(x) for x in row.split('[')[1].split(']')[0].split()] for row in z[i+1:i+5]])[[3,1,0,2]].T
 # Log2 odds against uniform bases, pseudocount 0.25/base/column.
 p=(m+.25)/(m.sum(1,keepdims=True)+1);v=np.rint(100*np.log2(p*4)).astype(int)
 # Exact null for the quantized scores. Threshold each strand at <=1e-4.
 prob=np.array([1.]);low=0
 for col in v:
  mn=col.min();low+=mn;r=np.zeros(len(prob)+col.max()-mn)
  for t in col-mn:r[t:t+len(prob)]+=prob*.25
  prob=r
 cut=low+np.searchsorted(-prob[::-1].cumsum()[::-1],-1e-4)
 mot.append(str(len(m))+' '+str(cut)+' '+' '.join(map(str,v.flatten())))
 rows.append([mid,name,len(m),cut/100])
save(o/'catalog.tsv','id name length thresholdBits',rows)
(temp/'profiles.txt').write_text('\n'.join(mot)+'\n')
for task in sys.argv[1:]:
 ds=np.load(temp/(task+'.npz'));seq=ds['X'][:,139:395].copy();f=ds['fold'];y=ds['y'];tr=f>=2;va=f==1;te=f==0
 seq.tofile(temp/(task+'.core'))
 if not (temp/(task+'.max')).exists():
  sp.run([temp/'motifscan',temp/(task+'.core'),temp/'profiles.txt',temp/(task+'.max'),temp/(task+'.hits')],check=True)
 strength=np.fromfile(temp/(task+'.max'),dtype=np.float32).reshape(len(mot),len(y)).T/100
 distinct=collections.defaultdict(list)
 for line in (temp/(task+'.hits')).open():
  i,j,p=map(int,line.split());distinct[i].append((p,j))
 cluster=[]
 for i in range(len(y)):
  s=sorted(distinct[i]);pos=[r[0] for r in s];ids=[r[1] for r in s]
  groups=[(p,list({k for loc,k in s if p<=loc<p+32})) for p in set(pos)]
  count=len(set(ids));nonoverlap=[]
  for p in pos:
   if not nonoverlap or p-nonoverlap[-1]>=10:nonoverlap.append(p)
  cluster.append([count,max([len(g) for _,g in groups],default=0),len(nonoverlap),len(set(ids[j] for j,p in enumerate(pos) if 64<=p<192)),len(pos),len(set(pos))])
 cluster=np.array(cluster)
 save(o/(task+'-motifCounts.tsv'),'profiles maxProfiles32 separatedPeaks centralProfiles totalHits uniqueMidpoints',cluster)
 pred={};records=[];params={}
 def add(name,v,val=-1,c=0):
  pred[name]=v;records.append([task,name,c,val,*stats(y[te],v)])
 for j,nn in enumerate(['profiles','maxProfiles32','separatedPeaks','centralProfiles','totalHits','uniqueMidpoints']):add(nn,cluster[te,j])
 for k,A in [('cluster',cluster),('motifMax',strength),('wordsAndMotifs',np.column_stack([strength,kmers(seq,4).toarray()]))]:
  ss=StandardScaler().fit(A[tr].astype(float));V=ss.transform(A.astype(float));best=-1
  for c in [.001,.1]:
   model=LogisticRegression(alpha=1/c,tol=1e-5,max_iter=500,solver='lbfgs').fit(V[tr],y[tr])
   val=ap(y[va],model.decision_function(V[va]))
   if val>best:win=model;best=val;reg=c
  add(k,win.decision_function(V[te]),best,reg)
  params[k+"Coef"]=win.coef_[0]/ss.scale_
  params[k+"Intercept"]=win.intercept_[0]-ss.mean_@params[k+"Coef"]
  if k=='motifMax':
   save(o/(task+'-motifWeights.tsv'),'id name width thresholdBits standardizedWeight',[[*rows[j],win.coef_[0,j]] for j in np.argsort(-win.coef_[0])])
 save(o/(task+'-motifs.tsv'),'task method C validationAP AP AUROC',records)
 np.savez_compressed(o/(task+'-motifs.npz'),**pred)
 np.savez_compressed(o/(task+'-motifCoefficients.npz'),**params)
 print(task,[(r[1],round(r[-1],3)) for r in records],flush=True)
