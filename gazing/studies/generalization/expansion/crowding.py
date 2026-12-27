"""Separate motif abundance from proximity. Use the same matched distal examples and splits."""
from common import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
task='denseTF'
z=np.load(temp/(task+'.npz'));fold=z['fold'];y=z['y'];tr=fold>=2;va=fold==1;te=fold==0
V=np.fromfile(temp/(task+'.max'),np.float32).reshape(879,len(y)).T/100
A=np.array([list(map(int,r.values())) for r in table(o/(task+'-motifCounts.tsv'))])
hits=collections.defaultdict(list)
for line in (temp/(task+'.hits')).open():
 i,k,p=map(int,line.split());hits[i].append(p)
# Max number of separated centers in any sliding interval. Greedy left-to-right is exact for this criterion.
def measure(s):
 unique=sorted(set(s));separated=[]
 for i in unique:
  if not separated or i-separated[-1]>=10:separated.append(i)
 return [max([sum((i<=j<i+width) for j in separated) for i in separated],default=0) for width in [32,64,96]]
B=np.array([measure(hits[i]) for i in range(len(y))])
assert A.shape[0]==len(B)
# One-to-one conditional ranking against examples on the same held-out chromosome with the same motif count.
t=table(o/'denseTF.tsv');p=np.flatnonzero(te);groups=collections.defaultdict(lambda:[[],[]])
for i in p:groups[z['group'][i],A[i,0]][y[i]].append(i)
pairs=np.array([(hi,lo) for a1,b1 in groups.values() for hi in b1 for lo in a1])
rr=[]
for key,v in [('maxProfiles32',A[:,1]),('separated32',B[:,0]),('separated64',B[:,1]),('separated96',B[:,2])]:
 diff=v[pairs[:,0]]-v[pairs[:,1]]
 rr.append([key,len(pairs),len(np.unique(pairs)),.5+.5*np.sign(diff).mean(),*stats(y[te],v[te])])
save(o/'conditional.tsv','stat pairsWithReuse uniqueElements conditionalWin AP AUROC',rr)
models=[];pred={}
for name,w in [('counts',A[:,[0,2,4,5]]),('countsAndClustering',np.column_stack([A[:,[0,2,4,5,1]],B])),('maxima',V),('maximaAndCounts',np.column_stack([V,A[:,[0,2,4,5]]])),('maximaCountsAndClustering',np.column_stack([V,A[:,[0,2,4,5,1]],B]))]:
 X=StandardScaler().fit(w[tr].astype(float)).transform(w.astype(float));best=-1
 for c in [.001,.1]:
  clf=LogisticRegression(alpha=1/c,max_iter=650,tol=1e-5,solver='lbfgs').fit(X[tr],y[tr]);val=ap(y[va],clf.decision_function(X[va]))
  if val>best:best=val;win=clf;reg=c
 pred[name]=win.decision_function(X[te]);models.append([name,reg,best,*stats(y[te],pred[name])])
save(o/'crowding.tsv','method C validationAP AP AUROC',models)
np.savez_compressed(o/'crowding.npz',**pred)
print(rr,models)
