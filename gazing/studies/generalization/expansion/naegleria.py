from common import *
verify(d/'predictions.lock')
b=d/'fit';m=np.load(b/'meta.npy');seq=np.load(b/'seq.npy')
em=np.load(b/'EM_sealed.npy');bs=np.load(b/'BS_sealed.npy')
tr=(m[:,2]>=2)&(em[:,1]>=5)
te=(m[:,2]==0)&((em[:,1]>=5)|(bs[:,1]>=5))
# Edge contrast screen. Every site shares the same central C. All four upstream and downstream channels are searched.
training=em[tr,0]*2>=em[tr,1];rows=[];screen=[]
se=np.concatenate([seq[tr],seq[te]])
for h,name in reps:
 u=np.concatenate([signal(z,h) for z in np.array_split(se,60)])
 # constant target, so a base-to-target association amounts to testing each oriented neighbor.
 n=len(training); lags=np.r_[-64:0,1:65];v=u[:,lags+64,:]
 mean=v[:n].mean(0);sd=v[:n].std(0)
 diff=(v[:n][training].mean(0)-v[:n][~training].mean(0))/np.maximum(sd,1e-10)
 idx=np.argsort(-diff.ravel())[:2]
 for j,k in enumerate(idx):screen.append([name,j+1,lags[k//4],bases[k%4],diff.ravel()[k]])
 sc=((v[n:]-mean)/np.maximum(sd,1e-10)).reshape(len(v)-n,-1)[:,idx].sum(1)
 for assay,target in [('EM',em),('BS',bs)]:
  take=target[te,1]>=5;y=(target[te,0]*2>=target[te,1])[take]
  rows.append([assay,129,name+'DirectedTwo',len(y),y.sum(),y.mean(),*stats(y,sc[take]),'-','-'])
 del u,v
save(o/'targetEdges.tsv','representation rank offset channel standardizedDifference',screen)
refs=[enc(x) for k,x in read_fasta(g/'indexed/holdout/119/reference.fa.gz')]
assert [len(x) for x in refs]==[int(line.split()[1]) for line in (b/'ref.txt').read_text().splitlines()]
joined=[]
for sid,pos,fold,st,group in m[te]:
 r=refs[sid];q=pos+st*np.arange(-267,256)
 if min(q)<0 or max(q)>=len(r):joined.append(np.full(523,4,np.uint8));continue
 x=r[q];joined.append(x if st==1 else np.array([2,3,0,1,4],np.uint8)[x])
long=np.array(joined);short=seq[te]
valid=long.max(1)<4
assert np.array_equal(long[valid,192:332],short[valid])
for n,p,X,ok in [(129,32,short,np.ones(len(short),bool)),(512,128,long,valid)]:
 cols=collections.defaultdict(list);peaks=collections.defaultdict(list)
 for z in np.array_split(X[ok],50):
  mono,iz=dna(z[:,11:],p)
  cols['identityAuto'].extend(iz.max(1));peaks['identityAuto'].extend(iz.argmax(1)+2)
  for h,k in reps:
   u=signal(z,h);G=graphZ(u,p)
   cols[k+'Auto'].extend(G.max(1));peaks[k+'Auto'].extend(G.argmax(1)+2)
   cols[k+'Fixed22'].extend(graph(u[:,128:384] if n==512 else u,22)[:,-1])
 np.savez_compressed(o/f'auto{n}.npz',meta=m[te][ok],EM=em[te][ok],BS=bs[te][ok],**cols,**{'lag'+k:v for k,v in peaks.items()})
 for assay,target in [('EM',em),('BS',bs)]:
  target=target[te][ok];take=target[:,1]>=5;y=(target[:,0]*2>=target[:,1])[take]
  for k,v in cols.items():
   frac=['-','-']
   if k in peaks:
    w=np.isin(np.array(peaks[k])[take],[9,10]);frac=[w[y].mean(),w[~y].mean()]
   rows.append([assay,n,k,len(y),y.sum(),y.mean(),*stats(y,np.array(v)[take]),*frac])
save(o/'naegleria.tsv','assay width method n positive prevalence AP AUROC peak9or10Positive peak9or10Negative',rows)
print(screen,flush=True)
