from hg import *
tasks=['PLS','pELS','dELS','CTCF-only','denseTF','promVsDistal']
samples={k:[] for k in tasks}
for c,rows in itertools.groupby(csv.reader((temp/'elements.tsv').open(),delimiter='\t'),lambda r:r[0]):
 if c not in info:continue
 rows=list(rows);p=np.array([int(x[1]) for x in rows]);ids=np.array([r[2] for r in rows])
 types=np.array([r[3] for r in rows]);size=np.array([int(r[4]) for r in rows]);tf=np.array([int(r[5]) for r in rows])
 genome=decode(c);n=len(genome);ok=(p>=267)&(p<n-256)
 gc=np.zeros(len(p),int);cg=gc.copy()
 for j in np.array_split(np.where(ok)[0],20):
  v=seq(p[j]);ok[j]=v.max(1)<4;gc[j],cg[j]=comp(v)
 counts=[]
 for task in tasks:
  used=collections.defaultdict(list);count=0
  pos=(types==({'denseTF':'dELS','promVsDistal':'PLS'}.get(task,task)))&ok
  if task=='denseTF':pos&=(tf>=8)
  matched=task in ['denseTF','promVsDistal']
  if matched:
   pool=np.where((types=='dELS')&ok&((tf<=1) if task=='denseTF' else True))[0]
   lookup=collections.defaultdict(list)
   for j in pool:lookup[gc[j]//6].append(j)
  for i in rng.permutation(np.where(pos)[0]):
   if count>=320:break
   center=p[i]
   if not valid(center,used):continue
   if matched:
    near=gc[i]//6
    cand=np.array(lookup[near-1]+lookup[near]+lookup[near+1],int)
    cand=cand[(abs(gc[cand]-gc[i])<=5)&(abs(p[cand]-center)>2000)&(abs(size[cand]-size[i])<=50)]
    if len(cand)==0:continue
    weight=abs(gc[cand]-gc[i])+2*abs(cg[cand]-cg[i])+rng.random(len(cand))*2
    j=next((v for v in cand[np.argsort(weight)] if valid(p[v],used)),None)
    if j is None:continue
    ctrl=p[j];neg=[ids[j],tf[j],size[j],gc[j],cg[j]]
   else:
    candidates=center+rng.choice([-1,1],224)*rng.integers(3000,100001,224)
    candidates=candidates[(candidates>=267)&(candidates<n-256)]
    # All registered intervals are < 1 kb. Verify overlap explicitly with nearest intervals.
    z=np.searchsorted(p,candidates);a1=np.clip(z-1,0,len(p)-1);a2=np.clip(z,0,len(p)-1)
    keep=(abs(p[a1]-candidates)>size[a1]//2+290)&(abs(p[a2]-candidates)>size[a2]//2+290)
    candidates=candidates[keep]
    if not len(candidates):continue
    x=seq(candidates);g1,c1=comp(x)
    rank=abs(g1-gc[i])+abs(c1-cg[i])*1.5+rng.random(len(x))*3
    z=(abs(g1-gc[i])<=5)&(x.max(1)<4)
    idx=next((j for j in np.argsort(rank) if z[j] and valid(candidates[j],used)),None)
    if idx is None:continue
    ctrl=candidates[idx];neg=['background',-1,512,g1[idx],c1[idx]]
    left=np.searchsorted(p,ctrl-1400);right=np.searchsorted(p,ctrl+1401)
    assert np.all(abs(p[left:right]-ctrl)>size[left:right]//2+267)
   used[center//544].append(center);used[ctrl//544].append(ctrl)
   for lab,pt,attrs in [(1,center,[ids[i],tf[i],size[i],gc[i],cg[i]]),(0,ctrl,neg)]:
    samples[task].append(([task,c,pt,info[c],count,lab,*attrs],genome[pt-267:pt+256].copy()))
   count+=1
  counts.append(count)
 print(c,counts,flush=True)
for task,v in samples.items():
 # Suppress exact sequence duplicates across splits, keeping test priority and paired sampling.
 def canon(x):
  seq=x[11:];return min(seq.tobytes(),np.array([2,3,0,1],np.uint8)[seq[::-1]].tobytes())
 used=set();chosen=[]
 for i in sorted(range(0,len(v),2),key=lambda i:v[i][0][3]):
  pair=v[i:i+2];key=[canon(z[1]) for z in pair]
  if len(set(key))<2 or any(x in used for x in key):continue
  used.update(key);chosen.extend(pair)
 labels=[z[0] for z in chosen]
 save(o/f'{task}.tsv','task chrom center fold pair label id factors length GC CpG',labels)
 np.savez_compressed(temp/(task+'.npz'),X=np.stack([z[1] for z in chosen]),fold=[r[3] for r in labels],group=[int(r[1][3:]) for r in labels],y=[r[5] for r in labels])
 print(task,len(labels),flush=True)
