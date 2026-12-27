"""Ranking without annotation. Evaluate overlap only after scores have been written."""
from inputs import *
def scan():
 blocks=collections.defaultdict(list)
 for idx,(k,s) in enumerate(read_fasta(fa)):
  x=enc(s);allp=np.arange(267,len(s)-255,128)
  for pp in np.array_split(allp,1+len(allp)//480):
   if not len(pp):continue
   v=x[pp[:,None]+np.arange(-267,256)];ok=v.max(1)<4
   v=v[ok];p=pp[ok]
   if not len(v):continue
   blocks['sequence'].append(np.repeat(k,len(v)));blocks['center0'].append(p)
   blocks['identityAuto'].append(dna(v[:,11:],128)[1].max(1))
   for h,key in reps+extra:
    u=encode(v,h)
    blocks[key+'Auto'].append(graphZ(u,128).astype('f').max(1))
    blocks[key+'FTmax'].append(spectrum(u)[:,4:].max(1).astype('f'))
  print(idx+1,k,flush=True)
 np.savez_compressed(out/'whole-alga.npz',**{k:np.concatenate(l) for k,l in blocks.items()})
def assess():
 pool=np.load(out/'whole-alga.npz');g=pool['sequence'];p=pool['center0']
 fa,fb=families()
 anchor=[('NW_005178030.1',1582304),('NW_005178027.1',206560)]
 def overlap(g,p,sets):
  return np.array([any(l<i+256 and r>i-256 for l,r in sets[c]) for c,i in zip(g,p)])
 near=[np.where((g==k)&(abs(p-i)<256))[0] for k,i in anchor]
 def counted(g,p,sets):
  return sum(any(l<i+256 and r>i-256 for i in pos) for k in set(g) for pos in [p[g==k]] for l,r in sets[k])
 ov=[overlap(g,p,r) for r in (fa,fb)]
 rows=[];details=[]
 for key in pool.files[2:]:
  s=pool[key];top=[];used=set()
  for j in np.argsort(-s,kind='stable'):
   if (g[j],p[j]) in used:continue
   top.append(j)
   for k in range(-7,8):used.add((g[j],p[j]+128*k))
   if len(top)==1000:break
  assert len(top)==1000
  rows.append([key,len(s),*[sum(arr) for arr in ov],*[sum(arr[top]) for arr in ov],*[counted(g[top],p[top],f) for f in (fa,fb)],*[1+int((s>s[js].max()).sum()) if len(js) else '-' for js in near]])
  details.extend([[key,i+1,g[j],p[j],s[j],int(ov[0][j]),int(ov[1][j])] for i,j in enumerate(top)])
 save(out/'whole-alga.tsv','method windows all843windows all924windows top843windows top924windows distinct843 distinct924 rank843center rank924center',rows)
 save(out/'peaks.tsv','method rank sequence center0 score overlap843 overlap924',details)
if __name__=='__main__':
 if 'evaluate' not in sys.argv:scan()
 assess()
