"""Matched replay and linear-history controls. Invoke from any working directory."""
import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'generalization/expansion'))
import compare as cm
from common import *
z=root/'local-data/retrospective'
out=z/'data'
old='PLS pELS dELS CTCF-only denseTF promVsDistal wormClass wormLocal'.split()
new='humanCDS algaCDS algaFamily'.split()
extra=[('f28','direct28'),('f75','direct75')]
original=signal
def encode(v,h):
 if h not in ['f28','f75']:return original(v,h)
 f=int(h[1:])/100
 w=np.eye(5)[v,:4]
 # A finite causal convolution. Unknown bases are zero. All scored cores are called.
 r=w[:,11:].copy()
 for i in range(1,12):r+=w[:,11-i:523-i]*f**i
 return r
def replay(tasks):
 cm.o=out;cm.signal=encode
 for _,tag in extra:cm.models['1/'+tag]=cm.models['1/DNA']
 for t in tasks:
  cm.reps=extra if t in old else reps+extra
  cm.temp=temp if t in old else out
  cm.run(t);cm.evaluate(t)
if __name__=='__main__':
 replay(sys.argv[1:] or old+new)
