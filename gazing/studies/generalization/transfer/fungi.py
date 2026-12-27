from base import *
import re, bisect
from windows import peaks
def rc(s):return s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
def candidates(tag):
 for name,raw in fasta(tag):
  for strand,x in [('+',raw),('-',rc(raw))]:
   pos=[m.start()+2 for m in re.finditer(b'(?=AG[ACGT]{3}GT)',x) if m.start()>=18 and m.start()+35<=len(x)]
   flank=[x[i-20:i]+x[i+3:i+33] for i in pos]
   edges=[]
   for j,q in enumerate(pos):
    edges.append([])
    a=bisect.bisect_left(pos,q-130);b=bisect.bisect_right(pos,q-45)
    for k in range(a,b):
     mat=sum(i==l for i,l in zip(flank[k],flank[j]))
     if mat>=25:edges[-1].append((k,mat))
   for kind,cut,unit,unique in [('primary',35,8,5),('relaxed',25,4,3)]:
    dp=[];paths=[]
    for j,lst in enumerate(edges):
     prev=max(((dp[k][0]+1,dp[k][1]+w,k) for k,w in lst if w>=cut),default=(1,0,-1))
     dp.append(prev)
     if prev[0]<unit:continue
     inds=[];k=j
     while k!=-1:
      inds.append(pos[k]);k=dp[k][2]
     inds=inds[::-1]
     codons=[x[k:k+3].decode() for k in inds]
     if len(set(codons))>=unique:
      paths.append((len(inds),prev[1]/(len(inds)-1)/50,inds,codons))
    chosen=[]
    for l,s,ii,cc in sorted(paths,key=lambda t:(-t[0],-t[1],t[2][0])):
     a=ii[0];b=ii[-1]+3
     if any(u<b and v>a for u,v in chosen):continue
     chosen.append((a,b))
     if strand=='-':a,b=len(raw)-b,len(raw)-a
     yield [tag,kind,name,a,b,strand,l,s,len(set(cc)),','.join(str(v if strand=='+' else len(raw)-v-3) for v in ii),''.join(cc)]
def evaluate(tag):
 o=d/'results';src=d/'blind'/str(tag)
 file=o/f'parser{tag}.tsv'
 save(file,'gg definition contig start end strand units flank_identity diversity positions joined',list(candidates(tag)))
 rows=table(file)
 z=np.load(src/'pred.npz');meta=z['meta'];names=json.loads((src/'seq.json').read_text())
 byseq={name:np.where(meta[:,0]==i)[0] for i,name in enumerate(names)}
 result=[];summary=[]
 for key in z.files:
  if key=='meta':continue
  score=z[key];idx=peaks(meta,score,1000)
  rank=np.empty(len(meta),int);rank[np.argsort(-score,kind='stable')]=np.arange(1,len(meta)+1)
  for kind in ('primary','relaxed'):
   rr=[(i,row) for i,row in enumerate(rows) if row['definition']==kind]
   center=[];overlap=[]
   for i,row in rr:
    u,v=int(row['start']),int(row['end']);ix=byseq[row['contig']]
    sid=names.index(row['contig']);where=idx[meta[idx,0]==sid]
    x=meta[idx,1];mask=meta[idx,0]==sid
    c=np.flatnonzero(mask&(x+256>=u)&(x+256<v))+1
    ov=np.flatnonzero(mask&(x+512>u)&(x<v))+1
    xc=meta[ix,1]+256;ix=ix[(xc>=u)&(xc<v)]
    center.append(bool(len(c) and c[0]<=100));overlap.append(bool(len(ov) and ov[0]<=100))
    result.append([tag,i,kind,key,row['contig'],u,v,row['units'],min(rank[ix]) if len(ix) else '-',int(c[0]) if len(c) else '-',int(ov[0]) if len(ov) else '-'])
   summary.append([tag,kind,key,len(rr),sum(center),sum(overlap)])
 save(o/f'near{tag}.tsv','gg id definition method contig start end units best_raw_rank center_rank_1k overlap_rank_1k',result)
 save(o/f'hits{tag}.tsv','gg definition method loci center100 overlap100',summary)
 print('genome',tag,'candidates',collections.Counter((r['definition'],r['units']) for r in rows),flush=True)
if __name__=='__main__':
 verify(d/'predictions.lock');verify(d/'protocol.lock')
 for tag in [92,186]:evaluate(tag)
