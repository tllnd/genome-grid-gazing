"""Same number of predictors, same base compositions, scrambled column order."""
from common import *
from compare import kmers
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
import subprocess as sp
rng=np.random.default_rng(20261220)
mot=[]
for line in (temp/'profiles.txt').read_text().splitlines():
 v=list(map(int,line.split()));L=v[0];a0=np.array(v[2:]).reshape(L,4)
 mot.append(' '.join(map(str,[L,v[1],*a0[rng.permutation(L)].flatten()])))
(temp/'scrambled.txt').write_text('\n'.join(mot)+'\n')
out=[]
for task in ['denseTF','PLS','dELS']:
 name=task+'.scrambled'
 ds=np.load(temp/(task+'.npz'));y=ds['y'];fold=ds['fold'];tr=fold>=2;va=fold==1;te=fold==0
 X=ds['X'][:,139:395];assert np.array_equal(X.ravel(),np.fromfile(temp/(task+'.core'),np.uint8))
 if not (temp/(name+'.max')).exists():sp.run([temp/'motifscan',temp/(task+'.core'),temp/'scrambled.txt',temp/(name+'.max'),temp/(name+'.hits')],check=True)
 V=np.fromfile(temp/(name+'.max'),np.float32).reshape(len(mot),len(y)).T/100
 pred={};true=np.load(o/(task+'-motifs.npz'))
 for key,A in [('motifMax',V),('wordsAndMotifs',np.column_stack([V,kmers(X,4).toarray()]))]:
  ss=StandardScaler().fit(A[tr].astype(float));A=ss.transform(A.astype(float));best=-1
  for reg in [.001,.1]:
   clf=LogisticRegression(alpha=1/reg,solver='lbfgs',tol=1e-5,max_iter=500).fit(A[tr],y[tr]);val=ap(y[va],clf.decision_function(A[va]))
   if val>best:win=clf;best=val;c=reg
  p=win.decision_function(A[te]);pred[key]=p
  out.append([task,key,c,best,*stats(y[te],p),*stats(y[te],true[key])])
 np.savez_compressed(o/(task+'-null.npz'),**pred)
 print(out[-2:],flush=True)
save(o/'scrambled.tsv','task method C validationAP nullAP nullAUROC trueAP trueAUROC',out)
