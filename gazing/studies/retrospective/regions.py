from inputs import *
def regions():
 tr=[r for r in table(c/'tracks.tsv') if r['track']=='tandem']
 spans=intervals(tr);merged=collections.defaultdict(list);rows=[]
 for k in spans:
  s=merged[k]
  for a,b in sorted(set(spans[k])):
   if s and a<s[-1][1]:s[-1]=(s[-1][0],max(b,s[-1][1]))
   else:s.append((a,b))
 n=sum(map(len,merged.values()))
 peaks=table(out/'peaks.tsv');locs=collections.defaultdict(set)
 for key in sorted(set(r['method'] for r in peaks)):
  for r in peaks:
   if r['method']!=key:continue
   i=int(r['center0']);k=r['sequence']
   locs[key].update((k,a,b) for a,b in merged[k] if a<=i<b)
   if int(r['rank']) in [25,100,250,500,750,1000]:rows.append([key,r['rank'],len(locs[key]),n])
 save(out/'merged.tsv','method budget hitRegions regions',rows)
 save(out/'union.tsv','left right common onlyLeft onlyRight union',[[k,j,len(v&u),len(v-u),len(u-v),len(v|u)] for k,v in locs.items() for j,u in locs.items() if k<j])
if __name__=='__main__':regions()
def mix():
 tr=intervals(r for r in table(c/'tracks.tsv') if r['track']=='tandem')
 hits={};stats=[];detail=[]
 for k,arr in tr.items():
  s=[]
  for a,b in sorted(set(arr)):
   if s and a<s[-1][1]:s[-1]=(s[-1][0],max(b,s[-1][1]))
   else:s.append((a,b))
  hits[k]=s
 peaks=table(out/'peaks.tsv')
 for key in ['echo28FTmax','direct28FTmax','DNAFTmax']:
  rows=[[r for r in peaks if r['method']==m] for m in ['identityAuto',key]]
  for first in [0,1]:
   seq=collections.defaultdict(list);seen=set();n=count=0;ptr=[0,0]
   while count<1000:
    j=(first+count)%2
    while True:
     r=rows[j][ptr[j]];ptr[j]+=1
     k=r['sequence'];p=int(r['center0'])
     if all(abs(p-v)>=1024 for v in seq[k]):break
    seq[k].append(p);count+=1
    hit=[(k,l,b) for l,b in hits[k] if l<=p<b];seen.update(hit);n+=bool(hit)
    detail.append([key,first,count,r['method'],r['rank'],k,p,int(bool(hit))])
    if count in [25,100,250,500,750,1000]:stats.append([key,first,count,n,len(seen)])
 save(out/'mixture.tsv','partner partnerFirst budget hitCenters regions',stats)
 save(out/'mixture-ranks.tsv','partner partnerFirst rank source sourceRank sequence center0 hit',detail)
if __name__=='__main__':mix()
