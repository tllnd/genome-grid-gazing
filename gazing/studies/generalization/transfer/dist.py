"""DNA-only survey of ordered pairs, no phenotype input or motif arguments."""
from base import *
from scipy.signal import correlate
def survey(tag):
 if tag not in [153,1]:verify(d/'protocol.lock')
 cnt=np.zeros((128,4,4),dtype=np.int64)
 for name,seq in fasta(tag):
  x=enc(seq)
  for i in range(0,len(x),1<<18):
   block=x[i:i+(1<<18)+128];a=min(1<<18,len(x)-i)
   # Use chunked FFT cross-correlations, counting each left endpoint once.
   from scipy.fft import next_fast_len,irfft
   n=next_fast_len(len(block)+128,real=True)
   b=np.arange(4)[:,None]==block[None,:]
   right=rfft(b,n=n,axis=1);left=rfft(b[:,:a],n=n,axis=1)
   z=irfft(left.conj()[:,None,:]*right[None,:,:],n=n,axis=2)[:,:,1:129]
   cnt+=np.rint(z.transpose(2,0,1)).astype(np.int64)
 # Give the two DNA orientations equal weight.
 comp=np.array([2,3,0,1])
 c=cnt+cnt[:,comp,:][:,:,comp].transpose(0,2,1)
 ex=c.sum(1,keepdims=True)*c.sum(2,keepdims=True)/c.sum((1,2),keepdims=True)
 ratio=c/ex
 data=[]
 for i in range(128):
  near=[j for j in range(max(0,i-6),min(128,i+7)) if abs(i-j)>=2]
  for a in range(4):
   for b in range(4):
    r=ratio[i,a,b]
    if (a,b)>(comp[b],comp[a]):continue
    data.append([bases[a]+bases[b],i+1,cnt[i,a,b],r,r-np.median(ratio[near,a,b])])
 data.sort(key=lambda r:-r[-1])
 path=d/('dev' if tag in [153,1] else 'blind')/f'pairs{tag}.tsv'
 save(path,'pair spacing count enrichment local_excess',data)
if __name__=='__main__':
 for tag in map(int,sys.argv[1:]):survey(tag)
