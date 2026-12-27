from panel import *
import zipfile
c=root/'local-data/c169'
fa=c/'input/GCF_000258705.1.fa.gz'
pilot=root/'local-data/fourier'
def intervals(rows):
 x=collections.defaultdict(list)
 for r in rows:x[r.get('id',r.get('chr'))].append((int(r['start0']),int(r['end0'])))
 return x
def algae():return intervals(r for r in table(c/'tracks.tsv') if r['track']=='CDS')
def families():return [intervals(table(c/'identity'/file)) for file in ('family-C169.tsv','pooled-924-C169.tsv')]
def human():
 with zipfile.ZipFile(root/'local-data/hg38-self-host.zip') as f:
  for r in json.loads((pilot/'manifest.json').read_text())['regions']:
   k=r['chr'];a=r['start'];i=a//262144
   v=np.frombuffer(b''.join(f.read(f'data/hg38/blocks/{k}/{n}.dna') for n in range(i,i+4)),dtype=np.uint8)
   v=((v[:,None]>>np.array([6,4,2,0]))&3).astype(np.uint8).ravel()
   assert hashlib.sha256(v).hexdigest()==r['baseCodesSHA256']
   yield k,v,a,dict(train=2,validation=1,test=0)[r['split']]
def mask(n,spans,offset=0):
 m=np.zeros(n,bool)
 for left,right in spans:m[max(0,left-offset):max(0,right-offset)]=True
 return m
def build_pairs():
 rng=np.random.default_rng(20261220)
 lists={t:[] for t in new};seq={t:[] for t in new}
 hum=intervals(r for r in table(pilot/'truth.tsv') if r['task']=='cds')
 alg=algae();fam=families()[0]
 folds={r['id']:i%5 for i,r in enumerate(sorted(table(c/'scaffolds.tsv'),key=lambda x:-int(x['length'])))}
 for k,x,start,fold in list(human())+[(k,enc(s),0,folds[k]) for k,s in read_fasta(fa)]:
  isHum=k.startswith('chr')
  isCDS=mask(len(x),hum[k] if isHum else alg[k],start)
  for task in (['humanCDS'] if isHum else ['algaCDS','algaFamily']):
   grid=np.arange(267+rng.integers(544),len(x)-255,544)
   family=task=='algaFamily'
   if family:
    pos=np.array([(l+r)//2 for l,r in fam[k] if l>=267 and r<=len(x)-256],int)
    if not len(pos):continue
    guard=mask(len(x),[(l-256,r+267) for l,r in fam[k]])
    neg=grid[~guard[grid]]
   else:pos,neg=grid[isCDS[grid]],grid[~isCDS[grid]]
   def content(p):
    v=x[p[:,None]+np.arange(-267,256)];ok=v.max(1)<4
    return p[ok],np.isin(v[ok,11:],[1,3]).sum(1)
   pos,pg=content(pos);neg,ng=content(neg)
   used=set();matches=0
   def ok(p):return all(abs(p-i)>=544 for i in used) if family else True
   for i in rng.permutation(len(pos)):
    u=pos[i]
    if not ok(u):continue
    dist=abs(ng-pg[i])
    eligible=np.where(dist<=10)[0]
    if not len(eligible):continue
    order=eligible[np.argsort(dist[eligible]+rng.random(len(eligible)))]
    j=next((j for j in order if abs(u-neg[j])>=544 and ok(neg[j])),None)
    if j is None:continue
    v=neg[j]
    for label,p,gc in [(1,u,pg[i]),(0,v,ng[j])]:
     lists[task].append((k,start+p,fold,label,gc));seq[task].append(x[p-267:p+256])
    ng[j]=10000;used.update((u,v));matches+=1
    if not isHum and not family and matches>=round(len(x)/7000):break
 for task,rows in lists.items():
  vals=list(zip(*rows));groups=np.array(vals[0])
  for k in set(groups):
   loc=sorted(np.array(vals[1])[groups==k]);assert min(np.diff(loc))>=544
  np.savez_compressed(out/(task+'.npz'),X=np.array(seq[task]),fold=vals[2],group=groups,y=vals[3])
  save(out/(task+'.tsv'),'sequence center0 fold y GC',rows)
  print(task,collections.Counter(vals[2]),flush=True)
def original_metrics():
 alg=algae();lab={r['id']:mask(int(r['length']),alg[r['id']]) for r in table(c/'scaffolds.tsv')}
 vals=np.empty((1525614,5));n=0
 with gzip.open(c/'windows.tsv.gz','rt') as f:
  next(f)
  for line in f:
   fields=line.strip().split('\t')
   if fields[2]!='256':continue
   vals[n,0]=lab[fields[0]][int(fields[1])+128];vals[n,1:]=fields[-4:];n+=1
 assert n==len(vals) and vals[:,0].sum()==391516
 met=[[key,n,391516,*stats(vals[:,0],vals[:,i+1])] for i,key in enumerate(['audio','dna','composition','triplet'])]
 for row in met:assert abs(row[3]-float(next(r['ap'] for r in table(c/'transfer.tsv') if r['method']==row[0] and r['id']=='all')))<1e-5
 save(out/'original-alga.tsv','method n CDS AP AUROC',met)
 np.savez_compressed(out/'original-alga.npz',y=vals[:,0].astype(np.uint8),scores=vals[:,1:])
if __name__=='__main__':
 if 'original' in sys.argv:original_metrics()
 else:build_pairs()
