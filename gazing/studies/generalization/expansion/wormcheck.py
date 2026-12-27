from common import *
worms={};gaps=table(o/'wormEvidence.tsv');hits=collections.defaultdict(collections.Counter);dnaHits=collections.Counter();q20=collections.Counter()
for rec in table(o/'readMatches.tsv'):
 id=rec['id'];run=rec['run'];n=int(rec['reads'])
 if run.startswith('SRR326'):dnaHits[id]+=n
 else:hits[id][run]+=n;q20[id]+=int(rec['Q20'])
detail=[]
for r in gaps:
 j=r['id'];v=hits[j]
 detail.append([j,int(r['noncanonical']),r['DNA'],sum(v.values()),len(v),sum(c>=5 for c in v.values()),q20[j],dnaHits[j]])
save(o/'support.tsv','id noncanonical DNA RNAreads animals animals5 Q20reads DNAreads',detail)
detail={r[0]:r for r in detail};report=[]
for tag in ['wormClass','wormLocal']:
 lab=table(o/(tag+'.tsv'));test=[r for r in lab if r['fold']=='0']
 for cls in [0,1]:
  if tag=='wormLocal' and cls==0:continue
  positive=[detail[r['id']] for r in test if int(r['label'])==cls]
  report.append([tag,cls,len(positive),sum(x[3]>0 for x in positive),sum(x[4]>=2 for x in positive),sum(x[5]>=2 for x in positive),sum(x[6]>0 for x in positive),sum(x[-1]>0 for x in positive)])
 z=np.load(o/(tag+'-scores.npz'));y=z['y']
 assert np.array_equal(y,[int(v['label']) for v in test])
 slices={}
 for k in [1,2,3,4]:
  ok=[]
  for r in test:
   if r['id']=='-1':ok.append(True);continue
   x=detail[r['id']]
   ok.append([x[4]>=2,x[5]>=2,x[2]=='bothWGS',x[6]>0][k-1] and not x[7])
  mask=np.repeat(np.array(ok).reshape(-1,2).all(1),2)
  if mask.sum()<20:continue
  slices[['twoAnimals','fiveInTwo','bothWGS','Q20'][k-1]]=mask
 rows=[]
 for name,mask in slices.items():
  for key in ['terminalPair','maskedPair',str(z['chosen']),'DNAGraph','echo28Graph','DNAFT','echo28FT']:
   rows.append([name,key,mask.sum()//2,*stats(y[mask],z[key][mask])])
 save(o/(tag+'-sensitivity.tsv'),'subset method pairs AP AUROC',rows)
save(o/'directSupport.tsv','task label n withReads twoAnimals fiveEachInTwo anyQ20 anyJoinedDNAreads',report)
print('test evidence',report)
for code in [0,1]:
 vals=[v for v in detail.values() if v[1]==code and v[2] in ('retained','bothWGS')]
 print('retained',code,len(vals),sum(x[3]>0 for x in vals),sum(x[4]>=2 for x in vals),sum(x[5]>=2 for x in vals),sum(x[7]>0 for x in vals))
# Exploratory acceptor localization. Anchor the genomic left boundary, regardless of strand.
# Compare a fixed number of inward-facing bases for every candidate length. No motif filter.
ref={r.split()[0].decode():enc(r.split()[1]) for r in (temp/'worm.tsv').read_bytes().splitlines()}
table1=table(o/'wormClass.tsv');targets=[r for r in table1 if r['fold']=='0']
idx=np.arange(40,321);hshift=np.arange(-3,4)
def scan(x,s):
 left=x[s+np.arange(16)];right=x[s+idx[:,None,None]+hshift[None,:,None]-1-np.arange(16)]
 comp=np.array([2,3,0,1,4])
 return (left==comp[right]).sum(-1)
def order(v):
 # Rank from strongest to weakest. Ties are handled with fractional inclusion.
 return np.array([[(v>t).sum(),(v==t).sum()] for t in np.unique(v)])
results=[]
for v in targets:
 x=ref[v['chrom']];l=int(v['left']);length=int(v['length'])
 if l+323>=len(x) or x[l:l+323].max()>=4:continue
 s=scan(x,l)
 for version,arr in [('aligned',s[:,3]),('bestOf7',s.max(1))]:
  k=length-40;t=arr[k];strong=int((arr>t).sum());equal=int((arr==t).sum())
  win=np.clip((np.array([1,5,10,25])-strong)/equal,0,1)
  near=np.where(abs(idx-length)<=3)[0];pk=arr.max();within=((arr[near]==pk).sum()/(arr==pk).sum())
  results.append([v['id'],v['label'],version,length,t,strong+(1+equal)*.5,*win,within])
save(o/'wormSearch.tsv','id noncanonical method length matches16 rank top1 top5 top10 top25 within3',results)
for version in ['aligned','bestOf7']:
 for cls in ['0','1']:
  t=np.array([r[5:] for r in results if r[1]==cls and r[2]==version])
  print(version,cls,len(t),np.round(t.mean(0),4))
