"""Use Python + NumPy on plain FASTA. Report uncalibrated ranking scores only."""
import sys
from pathlib import Path
import numpy as np
bundle=np.load(Path(__file__).with_name('models.npz'))
matrix=bundle['profiles'];lens=bundle['lengths']
tasks=bundle['tasks'];weights=bundle['weights'];intercept=bundle['intercept']
def features(seq):
 if len(seq)!=512 or set(seq)-set('TCAG'):raise ValueError('Expected exactly 512 ACGT bases.')
 x=np.array(['TCAG'.index(k) for k in seq[128:384]],np.int32)
 q=np.lib.stride_tricks.sliding_window_view(x,4)@np.array([64,16,4,1])
 counts=np.bincount(q,minlength=256)
 # The analysis caps very weak matches at -10 bits, in hundredths of a bit.
 strength=np.full(len(lens),-1000,np.float32)
 for strand in [x,np.array([2,3,0,1])[x[::-1]]]:
  # Chunked scoring by motif length. Evaluate both strands over the central 256 bases.
  for width in np.unique(lens):
   ids=np.where(lens==width)[0];w=matrix[ids,:width,:]
   v=np.zeros((len(ids),len(x)+1-width),np.int32)
   for j in range(width):v+=w[:,j,:][:,strand[j:j+v.shape[1]]]
   strength[ids]=np.maximum(strength[ids],v.max(1))
 return np.r_[strength/100,counts]
def score(seq):return weights@features(seq)+intercept
def fasta(path):
 label=None;parts=[]
 for line in Path(path).read_text().splitlines():
  if line.startswith('>'):
   if label:yield label,''.join(parts)
   label=line[1:].split()[0];parts=[]
  elif line.strip():parts.append(line.strip().upper())
 if label:yield label,''.join(parts)
if __name__=='__main__':
 if len(sys.argv)!=2:raise SystemExit('Usage: python3 score.py example.fa')
 print('sequence','start','end',*tasks,sep='\t')
 for id,seq in fasta(sys.argv[1]):
  for j in range(0,len(seq)-511,128):
   w=seq[j:j+512]
   if set(w)-set('ACGT'):continue
   print(id,j,j+512,*[f'{v:.7f}' for v in score(w)],sep='\t')
