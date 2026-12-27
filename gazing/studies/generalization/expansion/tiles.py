"""Secondary chromosome scan. No element coordinates are used for selecting tiles."""
from hg import *
from compare import kmers,merge,frozen
import subprocess as sp
tasks=['PLS','dELS','pELS','CTCF-only']
coords=[];windows=[]
for c in sorted(info):
 if info[c]!=0:continue
 genome=decode(c);L=1280000
 for j in range(2000):
  left=int(rng.integers(5000,len(genome)-L-5000))
  if (genome[left-267:left+L+256]==4).any():continue
  centers=left+np.arange(0,L,128)
  windows.append(genome[centers[:,None]+np.arange(-267,256)])
  coords.extend([(c,p) for p in centers]);print(c,left,left+L,flush=True)
  break
assert len(coords)==50000
X=np.vstack(windows);del windows
core=X[:,139:395].copy();core.tofile(temp/'tiles.core')
if not (temp/'tiles.max').exists():
 sp.run([temp/'motifscan',temp/'tiles.core',temp/'profiles.txt',temp/'tiles.max',temp/'tiles.hits'],check=True)
V=np.fromfile(temp/'tiles.max',np.float32).reshape(879,len(core)).T/100
coeff={task:np.load(o/(task+'-coefficients.npz')) for task in tasks}
scores={task:{} for task in tasks}
def add(task,method,A,C):
 scores[task][method]=np.asarray(A@C[method+'Coef']+C[method+'Intercept']).ravel()
for task in tasks:
 C=np.load(o/(task+'-motifCoefficients.npz'))
 add(task,'wordsAndMotifs',np.column_stack([V,kmers(core,4).toarray()]),C)
 add(task,'motifMax',V,C)
add('dELS','spatial3mer',np.column_stack([kmers(X[:,11+j:11+j+64],3).toarray() for j in range(0,512,64)]),coeff['dELS'])
allwords=kmers(X[:,11:],4)
for task in tasks:add(task,'kmer4',allwords,coeff[task])
for h,key in [('dna','DNA'),(28,'echo28')]:
 for name in ['Graph','FT']:
  # Same trained global features as the matched-window task.
  vv=[]
  for z in np.array_split(X,150):
   sig=signal(z,h)
   vv.append((graphZ(sig,128) if name=='Graph' else spectrum(sig)[:,1:]).astype(np.float32))
  feat=np.concatenate(vv)
  for task in tasks:
   add(task,key+name,feat,coeff[task])
   if name=='Graph':
    scores[task][key+'Auto']=feat.max(1)
    if key=='echo28':scores[task]['GG1echo28']=frozen(feat,key)
chroms=np.array([r[0] for r in coords]);pos=np.array([r[1] for r in coords])
# Mark a hit if the predicted center is within 128 bp of the registered midpoint.
ref=collections.defaultdict(list)
for c,p,id,cat,l,n in csv.reader((temp/'elements.tsv').open(),delimiter='\t'):
 if cat in tasks and info.get(c)==0:ref[c,cat].append(int(p))
result=[];peaks=[]
for task in tasks:
 dist=np.full(len(coords),1000000)
 for c in set(chroms):
  ii=chroms==c;p=pos[ii];r=np.array(ref[c,task]);j=np.searchsorted(r,p)
  dist[ii]=np.minimum(abs(r[j.clip(max=len(r)-1)]-p),abs(r[(j-1).clip(min=0)]-p))
 y=dist<=128
 np.savez_compressed(o/(task+'-scan.npz'),chrom=chroms,pos=pos,y=y,**scores[task])
 for name,v in scores[task].items():
  block=np.zeros(len(coords),bool);hits=[]
  for i in np.argsort(-v,kind='stable'):
   if block[i]:continue
   hits.append(i)
   for q in range(max(0,i-7),min(len(coords),i+8)):
    if chroms[i]==chroms[q]:block[q]=True
   if len(hits)>=100:break
  result.append([task,name,len(y),int(y.sum()),y.mean(),*stats(y,v),int(y[hits].sum()),int(y[hits[:25]].sum())])
  for rank,i in enumerate(hits):peaks.append([task,name,rank+1,chroms[i],pos[i],v[i],int(y[i]),dist[i]])
save(o/'scan.tsv','task method n hits prevalence AP AUROC top100 top25',result)
save(o/'scanPeaks.tsv','task method rank chromosome center score hit nearestCenter',peaks)
