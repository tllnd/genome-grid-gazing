from common import *
from bisect import bisect_left
from itertools import chain
def rc(x):return x.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
ref={r.split()[0].decode():r.split()[1] for r in (temp/'worm.tsv').read_bytes().splitlines()}
cv=np.fromfile(temp/'cov.bin',np.uint8)
offset={};n=0
for k,v in ref.items():offset[k]=n;n+=len(v)+64
assert n==len(cv)
fold=folds(113)
canonical={b'GTAG',b'GCAG',b'ATAC',b'CTAC',b'CTGC',b'GTAT'}
def splice(x,l,r):return x[l:l+2]+x[r-2:r]
def terminal(x,l,r,k,trim):
 # Maximum fraction of Watson-Crick matches after moving one arm up to three bases.
 m=min(k,(r-l-2*trim-3)//2)
 if m<6:return -1
 return max(sum(i==j for i,j in zip(x[l+trim+max(0,t):l+trim+max(0,t)+m],rc(x[r-trim+min(0,t)-m:r-trim+min(0,t)])))/m for t in range(-3,4))
calls=collections.defaultdict(list);wat=collections.Counter();runs=set()
for line in (temp/'gaps.tsv').open():
 run,c,l,r,q=line.strip().split('\t');runs.add(run)
 calls[c,int(l),int(r),int(q)].append(run)
assert len(runs)==76
filtered=[];base=[];queries=[];stats0=collections.Counter()
for (c,l,r,q),runs0 in sorted(calls.items()):
 worms=[x for x in runs0 if x.startswith('SRR323')]
 if len(worms)<2:continue
 x=ref[c];off=offset[c]
 term=[splice(x,l+t,r+t) for t in range(q+1)]
 non=int(not any(z in canonical for z in term));cvg=[]
 for pos in (l,r):
  cvg.append(int(np.bitwise_or.reduce(cv[off+pos:off+pos+q+1])))
 hasgap=len(runs0)>len(worms)
 status='joinedDNA' if hasgap else ('bothWGS' if cvg==[3,3] else 'retained' if all(cvg) else 'insufficient')
 stats0[non,status]+=1
 b=l+q//2;e=r+q//2
 k=len(base);base.append([k,c,l,r,q,fold[c],non,status,len(worms),','.join(z.decode() for z in term),*cvg])
 if hasgap or not all(cvg):continue
 for j in range(q+1):
  word=x[l+j-19:l+j]+x[r+j:r+j+19]
  if len(word)==38 and not set(word)-set(b'ACGT'):queries.append([k,word.decode()])
 if r-l<40 or r-l>320 or q>4 or b<400 or e+400>len(x):continue
 if set(x[b-400:e+400])-set(b'ACGT'):continue
 inner=x[b+6:e-6];gc=(inner.count(b'G')+inner.count(b'C'))/len(inner)
 # Full and masked terminal alignment. No secondary-structure model or thermodynamic claim.
 endscore=terminal(x,b,e,24,0);masked=terminal(x,b,e,16,6)
 filtered.append([k,c,b,e,fold[c],non,len(worms),q,r-l,gc,endscore,masked,status])
save(o/'wormEvidence.tsv','id chrom left0 right0 equalShifts fold noncanonical DNA RNAanimals possibleEnds leftGenomeMask rightGenomeMask',base)
save(o/'wormCounts.tsv','noncanonical DNA loci',[[*k,v] for k,v in sorted(stats0.items())])
save(o/'wormPool.tsv','id chrom left right fold noncanonical RNAanimals equalShifts length GC endPair trimmedPair DNA',filtered)
(temp/'words.txt').write_text(''.join(str(k)+' '+w+'\n' for k,w in queries))
print(stats0,len(filtered),flush=True)
rng=np.random.default_rng(20261220)
def payload(c,l,r):
 x=ref[c];m=(l+r)//2
 # Exclude 10 bases per junction, including all possible defining dinucleotides.
 z=x[m-277:l-4]+x[l+6:r-6]+x[r+4:m+266]
 assert len(z)==523 and not set(z)-set(b'ACGT')
 return enc(z)
def emit(tag,pairs):
 # Remove exact duplicate windows across folds, preserving the preassigned test fold.
 seen=set();data=[];labels=[]
 for j,(pos,neg) in enumerate(sorted(pairs,key=lambda z:z[0][4])):
  group=[pos,neg];arr=[payload(v[1],v[2],v[3]) for v in group]
  keys=[min(x[11:].tobytes(),np.array([2,3,0,1],np.uint8)[x[11:][::-1]].tobytes()) for x in arr]
  if len(set(keys))!=2 or any(key in seen for key in keys):continue
  seen.update(keys)
  for lab,item,x in zip((1,0),group,arr):
   labels.append([j,lab,*item]);data.append(x)
 save(o/(tag+'.tsv'),'pair label id chrom left right fold noncanonical RNAanimals equalShifts length GC endPair trimmedPair DNA',labels)
 def block(r):
  cp=list(ref).index(r[3]);return cp*200+(pos0[r[0]]//250000)
 pos0={r[0]:r[4] for r in labels if r[1]==1}
 np.savez_compressed(temp/(tag+'.npz'),X=np.stack(data),fold=[r[6] for r in labels],group=[block(r) for r in labels],y=[r[1] for r in labels],extra=[r[-3:-1] for r in labels],names=['terminalPair','maskedPair'])
 print(tag,collections.Counter(x[6] for x in labels),flush=True)
# Match noncanonical sites to independently RNA-supported canonical sites on the same scaffold.
pool=collections.defaultdict(list)
for v in filtered:
 if not v[5]:pool[v[1],v[8]//10].append(v)
used=set();pair=[];decoys=[]
for v in sorted((r for r in filtered if r[5]),key=lambda z:(-z[6],z[0])):
 k,c,b,e,f,non,count,q,length,gc,_,__,state=v;x=ref[c]
 window=max(5,int(length*.12));eligible=[]
 for u in chain.from_iterable(pool[c,j] for j in range((length-window)//10,(length+window)//10+1)):
  if u[0] in used or abs(u[8]-length)>window or abs(u[9]-gc)>.05 or abs(u[2]-b)<600:continue
  cost=abs(u[8]-length)/window+abs(u[9]-gc)*15+abs(u[7]-q)*.2+abs(u[6]-count)/55
  eligible.append((cost,u))
 if eligible:
  u=min(eligible)[1];used.add(u[0]);pair.append([v,u])
 # Local reference displacement. Keep both cuts noncanonical. Do not call a decoy a measured negative.
 for t in rng.permutation(np.r_[-35:-11,12:36]):
  l=b+t;r=e+t
  if splice(x,l,r) in canonical or any((c,l-i,r-i,j) in calls for j in range(9) for i in range(j+1)):continue
  if set(x[l-320:r+320])-set(b'ACGT'):continue
  z=x[l+6:r-6];control=[-1,c,l,r,f,1,0,0,length,(z.count(b'C')+z.count(b'G'))/len(z),terminal(x,l,r,24,0),terminal(x,l,r,16,6),'decoy']
  decoys.append([v,control]);break
emit('wormClass',pair);emit('wormLocal',decoys)
