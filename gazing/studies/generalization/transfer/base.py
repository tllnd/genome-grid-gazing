from pathlib import Path
import csv, ctypes as ct, hashlib, json, gzip, sys, collections, time, os
import numpy as np
from scipy.fft import rfft
root=Path(__file__).resolve().parents[4]
g=root/'local-data/generalization'
d=g/'transfer-v1'
build=d/'build'
lib=ct.CDLL(str(build/'scan.dylib'))
P=np.ctypeslib.ndpointer(flags='C_CONTIGUOUS')
for func,args in [(lib.project,[P,ct.c_int,ct.c_int,ct.c_int,P]),(lib.sound,[P,ct.c_int,ct.c_int,P,P]),(lib.composition,[P,ct.c_int,ct.c_int,ct.c_int,P,P])]:
 func.restype=None;func.argtypes=args
def table(p):
 with Path(p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,cols,data):
 with Path(p).open('w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(data)
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def lock(p,paths):
 data={str(z.relative_to(root)):sha(z) for z in sorted(paths)}
 txt=json.dumps(data,indent=2,sort_keys=True)+'\n'
 if p.exists():assert p.read_text()==txt,'lock drift '+str(p)
 else:p.write_text(txt)
def verify(p):
 for name,h in json.loads(p.read_text()).items():assert sha(root/name)==h,name
bases='TCAG'
codes=np.full(256,4,np.uint8)
for i,b in enumerate(bases):codes[ord(b)]=i
def folds(tag):return {r['contig']:int(r['fold']) for r in table(g/f'splits/{tag}.tsv')}
def fasta(tag):
 tier={1:'development',153:'development',186:'development',92:'reserve',119:'holdout'}[tag]
 valid=folds(tag)
 with gzip.open(g/f'indexed/{tier}/{tag}/reference.fa.gz','rb') as f:
  for record in f.read().split(b'>')[1:]:
   name,seq=record.split(b'\n',1);name=name.split()[0].decode()
   if name in valid:yield name,b''.join(seq.split()).upper()
def enc(x):return codes[np.frombuffer(x,dtype=np.uint8)]
banks={h:np.fromfile(build/f'{h}.f64',np.float64) for h in [0,28,75]}
def render(x,h,start=0):
 assert x.dtype==np.uint8
 if h=='dna':return np.eye(5,dtype=np.float64)[x,:4].copy()
 y=np.empty((len(x),4),np.float64);lib.sound(x,len(x),start,banks[h],y);return y
def graph(a,p):
 assert a.dtype==np.float64 and a.shape[-1]==4 and p<=128
 m,n,c=a.shape;out=np.empty((m,p-1),np.float32)
 lib.project(np.ascontiguousarray(a),n,m,p,out);return out
def spectrum(a):
 n=a.shape[1];v=(a-a.mean(axis=1,keepdims=True))*np.hanning(n)[None,:,None]
 s=(abs(rfft(v,axis=1))**2).sum(axis=2);s[:,1:-1]*=2
 return s/np.maximum(s.sum(axis=1,keepdims=True),1e-20)
if __name__=='__main__':
 i=np.arange(512);x=(((i*19+i*i*5)%61)%4).astype(np.uint8)
 for h in banks:
  ref=json.loads((build/f'{h}.json').read_text());y=render(x,h)
  np.testing.assert_allclose(y,np.array(ref['y']).T,atol=1e-10)
  pred=graph(y[None,:,:],128)[0,np.array([2,7,22,43,121,128])-2]
  np.testing.assert_allclose(pred,ref['p'],atol=1e-7)
 print('Audio and graph parity OK')
