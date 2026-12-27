"""Apply matched histories to one grid. Old recurrent periods are supplied explicitly."""
from panel import *
from scipy.signal import lfilter
src=root/'local-data/peritrich'
def go(t,lag):
 names=[];pos=[];half=[];scores=collections.defaultdict(list)
 with (src/f'old/{t}.fa').open() as f:
  for h in f:
   k=h[1:].split()[0];x=enc(next(f).strip().upper().encode())
   start=np.arange(384,len(x)-512,128)
   if not len(start):continue
   idx=start[:,None]+np.arange(256)
   good=x[idx].max(1)<4;idx=idx[good];start=start[good]
   if not len(start):continue
   names.extend([k]*len(start));pos.extend(start);half.extend([int(hashlib.sha256(k.encode()).hexdigest(),16)%2]*len(start))
   for hh,label in reps+extra:
    if (hh,label) in extra:
     a=render(x,'dna');f0=int(hh[1:])/100
     v=lfilter(f0**np.arange(12),[1.],a,axis=0)
    else:v=render(x,hh)
    for i in range(0,len(idx),512):
     gr=graph(v[idx[i:i+512]],64)
     scores[label+'22bp'].append(gr[:,20]);scores[label+'recurrent'].append(gr[:,lag-2])
     lags=np.arange(1,64)
     scores[label+'Auto'].append(((gr*255-lags)/np.sqrt(lags)).max(1).astype('f'))
 print(t,len(pos),flush=True)
 np.savez_compressed(out/f'{t}-interior.npz',seq=names,start=pos,half=half,**{k:np.concatenate(a) for k,a in scores.items()})
def assess():
 data=list(csv.DictReader((src/'ciliate-evidence.csv').open()));ranks=[];results=[]
 for t in 'EC':
  by=collections.defaultdict(list)
  for r in data:
   if r['key'][0]==t:by[r['record']].append(r)
  d=np.load(out/f'{t}-interior.npz');seq=d['seq'];p=d['start'];h=d['half']
  for key in d.files[3:]:
   s=d[key];used=set();hits=[]
   for j in range(2):
    ix=np.where(h==j)[0];records=[]
    for i in ix[np.argsort(-s[ix],kind='stable')]:
     k=seq[i];a=p[i]
     if any(seq[n]==k and abs(a-p[n])<1256 for n in records):continue
     records.append(i);mid=a+128;opts=[]
     for r in by[k]:
      if r['key'] in used:continue
      l,b=int(r['start0']),int(r['end0']);dist=max(0,l-mid,mid-b+1)
      if dist<=128:opts.append((dist,abs(l+b-1-2*mid),r['key'],r))
     hit=min(opts)[-1] if opts else {}
     if hit:used.add(hit['key']);hits.append(hit)
     ranks.append([t,key,j,len(records),k,a,s[i],hit.get('key','-'),hit.get('family','-'),hit.get('raw_words','-')])
     if len(records)==50:break
   results.append([t,key,len(s),len(hits),len(set(r['family'] for r in hits)),sum(int(r['raw_words'])>0 for r in hits)])
 save(out/'interior-ranks.tsv','species method half rank seq start0 score locus family rawWords',ranks)
 save(out/'interior.tsv','species method windows loci families rawSupport',results)
if __name__=='__main__':
 if 'evaluate' not in sys.argv:go('E',43);go('C',46)
 assess()
