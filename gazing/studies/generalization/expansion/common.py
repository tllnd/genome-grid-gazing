import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'transfer'))
from base import *
from sklearn.metrics import average_precision_score as ap,roc_auc_score as auc
a=g/'expansion';o=a/'results';dat=a/'data';temp=a/'build';raw=a/'raw'
reps=[('dna','DNA'),(0,'dry'),(28,'echo28'),(75,'echo75')]
def read_fasta(f):
 with gzip.open(f,'rb') as stream:
  for record in stream.read().split(b'>')[1:]:
   k,seq=record.split(b'\n',1);yield k.split()[0].decode(),b''.join(seq.split()).upper()
def signal(v,h):
 # first 11 bases are context. Pad to a multiple of four so each test region has the same starting phase.
 w=(-v.shape[1])%4
 if w:v=np.pad(v,((0,0),(0,w)),constant_values=4)
 return render(v.ravel(),h).reshape(len(v),v.shape[1],4)[:,11:v.shape[1]-w,:]
def graphZ(u,p):
 n=u.shape[1];lags=np.arange(2,p+1)
 return (graph(u,p)-(lags-1)/(n-1))*(n-1)/np.sqrt(lags-1)
def dna(u,p):
 n=u.shape[1];x=np.ascontiguousarray(u,dtype=np.uint8);assert x.max()<4
 k=np.empty((len(x),20),np.float32);v=np.empty((len(x),p-1),np.float32)
 lib.composition(x,n,len(x),p,v,k)
 return k,(v-(k[:,:4]**2).sum(1)[:,None])*np.sqrt(n-np.arange(2,p+1))
def stats(y,s):
 s=np.asarray(s,dtype=float)
 return [ap(y,s),auc(y,s)]
