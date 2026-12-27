from base import *
def build_sites():
 verify(d/'dist.lock');o=d/'fit'
 raw=(o/'ref.bin').read_bytes();x=enc(raw)
 lens=[r.split() for r in (o/'ref.txt').read_text().splitlines()]
 sizes=np.array([int(n) for name,n in lens]);off=np.r_[0,sizes.cumsum()]
 foldmap=folds(119);cv=np.array([foldmap[name] for name,n in lens])
 assert len(x)==off[-1]
 def read(i):
  a=np.memmap(o/f'map{i}.bin',dtype=np.uint32,mode='r').reshape(-1,3)
  assert a.shape[0]==int(table(o/'QC.tsv')[i]['matched_rows'])
  assert (np.bincount(a[:,0],minlength=len(x))<=1).all()
  return a
 step=np.r_[0,((sizes+499)//500).cumsum()]
 def locate(loc):
  sid=np.searchsorted(off,loc,side='right')-1
  return sid,loc-off[sid]
 b=np.repeat((np.arange(step[-1],dtype=np.int32)),500)
 tsum=np.zeros(step[-1]);msum=tsum.copy()
 for i in range(3):
  a=read(i)
  for j in range(0,len(a),1000000):
   loc,m,n=a[j:j+1000000].T;sid,pos=locate(loc)
   grp=step[sid]+pos//500
   tsum+=np.bincount(grp,weights=n,minlength=len(tsum))
   msum+=np.bincount(grp,weights=m,minlength=len(msum))
 selected=(tsum>=100)&(msum>.04*tsum)
 keys=[]
 for j,(name,num) in enumerate(lens):
  starts=np.where(selected[step[j]:step[j+1]])[0]
  for start in starts:
   u=off[j]+500*start;v=min(off[j+1],u+500)
   keys.append(u+np.where((x[u:v]==1)|(x[u:v]==3))[0])
 loc=np.concatenate(keys)
 sid,pos=locate(loc)
 ok=(pos>=75)&(pos<sizes[sid]-75)
 loc=loc[ok];sid=sid[ok];pos=pos[ok]
 direction=np.where(x[loc]==1,1,-1)
 seq=x[loc[:,None]+direction[:,None]*np.arange(-75,65)]
 flip=np.array([2,3,0,1,4],np.uint8);seq[direction==-1]=flip[seq[direction==-1]]
 ok=(seq.max(axis=1)<4)
 seq=seq[ok];loc=loc[ok];sid=sid[ok];pos=pos[ok];direction=direction[ok]
 assert (seq[:,75]==1).all()
 # Priority test, then validation, then training. Ignore cross-partition copies in lower priority partitions.
 f=cv[sid];part=np.minimum(f,2);_,inv=np.unique(seq[:,11:],axis=0,return_inverse=True)
 first=np.full(inv.max()+1,9);np.minimum.at(first,inv,part)
 keep=(part==first[inv]);print('solvent bins, sites, duplicate exclusions',selected.sum(),len(seq),(~keep).sum(),flush=True)
 ix=loc[keep];meta=np.stack([sid[keep],pos[keep],f[keep],direction[keep],(step[sid]+pos//500)[keep]],1)
 np.save(o/'seq.npy',seq[keep]);np.save(o/'meta.npy',meta)
 for i,label in [(3,'EM'),(4,'BS')]:
  a=read(i)
  target=np.zeros((len(ix),2),np.uint32)
  for j in range(0,len(a),1000000):
   k=a[j:j+1000000];p=np.searchsorted(ix,k[:,0]);sel=(p<len(ix))&(ix[p.clip(max=len(ix)-1)]==k[:,0])
   target[p[sel]]=k[sel,1:]
  np.save(o/(label+'_sealed.npy'),target)
  if label=='EM':
   target[meta[:,2]==0]=0;np.save(o/'train.npy',target)
if __name__=='__main__':build_sites()
