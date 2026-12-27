"""Yeast dyad positions. Learn a phase template from the flanks on chromosomes I-X only."""
from common import *
import struct
from sklearn.linear_model import LogisticRegression
f=(dat/'sacCer2.2bit').open('rb')
def nums(n):return struct.unpack('<'+'I'*n,f.read(n*4))
sig,ver,n,res=nums(4);assert sig==0x1a412743 and n==18
offsets={}
for _ in range(n):
 key=f.read(f.read(1)[0]).decode();offsets[key]=nums(1)[0]
def read(c):
 f.seek(offsets[c]);size,count=nums(2);starts=nums(count);lengths=nums(count)
 num=nums(1)[0];f.seek(8*num+4,1)
 v=np.frombuffer(f.read((size+3)//4),np.uint8)
 b=((v[:,None]>>np.array([6,4,2,0],np.uint8))&3).flatten()[:size]
 for l,n in zip(starts,lengths):b[l:l+n]=4
 return b
chrom='I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split()
seqs=[read('chr'+c) for c in chrom]
calls=[v.split() for v in (dat/'yeast5.txt').read_text().splitlines() if v.strip()]
print('inputs',len(calls),flush=True)
rows=[]
for c,p,v,snr in calls:
 i=chrom.index(c[3:]);p=int(p)
 if 130<p<len(seqs[i])-130:rows.append([i,p,float(snr)])
g0=np.array([r[0] for r in rows]);pos=np.array([r[1] for r in rows]);snr=np.array([r[2] for r in rows])
x=np.stack([seqs[i][p-120:p+121] for i,p,_ in rows])
ok=x.max(1)<4;x=x[ok];g0=g0[ok];pos=pos[ok];snr=snr[ok]
tr=g0<10;va=(g0>=10)&(g0<12);te=g0>=12
# Resolve whether the reported positions are one- or zero-based by the established
# symmetric A(-3)/T(+3) anchor on the training chromosomes only.
checks=[((x[tr,120+j-3]==2).mean()+(x[tr,120+j+3]==0).mean(),j) for j in [-1,0]]
bias=max(checks)[1];origin=120+bias
print('origin',checks,'using',bias,'sizes',tr.sum(),va.sum(),te.sum(),flush=True)
save(o/'dyads.tsv','chrom reportedPosition center0 snr split',[[chrom[i],p,p+bias,s,'train' if i<10 else 'validation' if i<12 else 'test'] for i,p,s in zip(g0,pos,snr)])
# WW signals are dinucleotides consisting of A or T. Use only two outer flanks.
t=np.r_[np.arange(-72,-30),np.arange(30,72)]
def weak(X,j):
 b=X[:,origin+j+t];c=X[:,origin+j+t+1];return ((b%2==0)&(c%2==0)).astype(float)
def four(values,periods):
 z=values-values.mean(1,keepdims=True)
 return z@np.exp(2j*np.pi*(t[:,None]+.5)/np.array(periods)[None,:])/len(t)
periods=np.arange(7,16.001,.05)
train_ww=weak(x[tr],0)
# Subtract the per-flank background; rank by coherent amplitude.
avg=train_ww.mean(0)[None,:];f0=four(avg,periods)[0]
j=np.argmax(abs(f0));period=periods[j]
save(o/'dyadSpectrum.tsv','period trainMagnitude real imag',[[p,abs(s),s.real,s.imag] for p,s in zip(periods,f0)])
print('period',period,abs(f0[j]),flush=True)
scores={};summaries=[]
def score(n,k,s):
 scores[n,k]=s
def eval_scores(n,shifts):
 pos=scores[n,0]
 for k in shifts:
  m=scores[n,-k];p=scores[n,k];win=.5*((pos>m).astype(float)+(pos>p).astype(float))+.25*((pos==m).astype(float)+(pos==p).astype(float))
  summaries.append([n,k,len(win),win.mean(),win[snr[te]>=np.median(snr[tr])].mean(),(pos>(m+p)/2).mean()])
def wwscore(v):return (four(v,[period])[:,0]*np.conjugate(f0[j])).real
for k in range(-25,26):
 v=weak(x[te],k)
 z=four(v,[period])[:,0];score('phase',k,(z*f0[j].conjugate()).real);score('magnitude',k,abs(z))
 score('WWtemplate',k,v@(avg-avg.mean()).ravel())
for name in ['phase','magnitude','WWtemplate']:eval_scores(name,range(1,26))
# Fit the same type of regularized comparison to aligned flank features under both shifts.
def design(X,k,h):
 if h=='WW':return weak(X,k)
 if h=='dna':return np.eye(4)[X[:,origin+k+t]].reshape(len(X),-1)
 pieces=[]
 for batch in np.array_split(X,max(1,len(X)//400)):
  win=batch[:,origin+k-83:origin+k+73]
  u=signal(win,h);pieces.append(u[:,t+72].reshape(len(u),-1).astype(np.float32))
 return np.concatenate(pieces)
for key,method in [('WW','WWlogistic'),('dna','basePositions'),(0,'dryPositions'),(28,'echo28Positions'),(75,'echo75Positions')]:
 xx=x[~te];sign=np.random.default_rng(20261220).choice([-5,5],size=len(xx))
 negative=np.empty((len(xx),84 if key=='WW' else 336),np.float32)
 for k in [-5,5]:negative[sign==k]=design(xx[sign==k],k,key)
 delta=design(xx,0,key)-negative
 train=delta[tr[~te]];dev=delta[va[~te]]
 best=-1
 for c in [.001,.1]:
  # Paired logistic loss. Include the reverse contrast to enforce antisymmetry.
  z=LogisticRegression(alpha=1/c,fit_intercept=False,solver='lbfgs',max_iter=300,tol=1e-5)
  z.fit(np.vstack([train,-train]).astype(float),np.repeat([1,0],len(train)))
  vals=dev@z.coef_[0];acc=(vals>0).mean()
  if acc>best:best=acc;coef=z.coef_[0]
 for k in [0,-5,5,-10,10]:score(method,k,design(x[te],k,key)@coef)
 eval_scores(method,[5,10])
 print(method,best,flush=True)
save(o/'yeast.tsv','model offset testDyads pairedWin strongWin aboveMeanOfBoth',summaries)
np.savez_compressed(o/'yeast.npz',chrom=g0[te],pos=pos[te],**{m+str(k):sc for (m,k),sc in scores.items()})
