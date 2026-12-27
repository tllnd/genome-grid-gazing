from base import *
def scan(tag):
 out=d/('dev' if tag in (1,153) else 'blind')/str(tag)
 if tag not in (1,153):verify(d/'protocol.lock')
 out.mkdir(exist_ok=True)
 n,step=(2000,2000) if tag==153 else (512,128)
 fs=folds(tag);p=128;names=[];start=time.time()
 with (out/'rows.f32').open('wb') as raw:
  for sid,(name,seq) in enumerate(fasta(tag)):
   names.append(name);x=enc(seq)
   if len(x)<n:continue
   # 1 Mb chunks preserve the preceding 11 bases and absolute beat phase.
   stride=step*4096
   for lo in range(0,len(x)-n+1,stride):
    a=np.arange(lo,min(len(x)-n+1,lo+stride),step)
    pos=a[:,None]+np.arange(n)
    z=x[pos];keep=z.max(axis=1)<4
    if not keep.any():continue
    a=a[keep];z=z[keep];m=len(a)
    left=max(0,lo-11);src=x[left:a[-1]+n]
    idx=a[:,None]-left+np.arange(n)
    ident=np.empty((m,p-1),np.float32);k=np.empty((m,20),np.float32)
    lib.composition(z,n,m,p,ident,k)
    rows=[np.stack([np.full(m,sid),a,np.full(m,fs[name])],1),k,ident]
    for h in ['dna',0,28,75]:
     y=render(src,h,left)
     features=[]
     for j in range(0,m,512):
      w=y[idx[j:j+512]]
      gr=graph(w,p)
      band=spectrum(w)
      bf=band[:,:-2]+band[:,1:-1]+band[:,2:]
      ff=bf[:,3:].max(1)
      fx=graph(w[:,128:384,:],22)[:,-1] if n==512 else gr[:,20]
      features.append(np.column_stack((gr,fx,ff,bf[:,int(round(n/22))-1])))
     rows.append(np.vstack(features))
    arr=np.column_stack(rows).astype('<f4');assert arr.shape[1]==670 and np.isfinite(arr).all()
    arr.tofile(raw)
   if sid%50==0:print(tag,sid,len(fs),raw.tell()//2680,round(time.time()-start,1),flush=True)
 (out/'seq.json').write_text(json.dumps(names))
 print('finished',tag,round(time.time()-start,1),flush=True)
if __name__=='__main__':
 for tag in map(int,sys.argv[1:]):scan(tag)
