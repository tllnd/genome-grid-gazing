"""Secondary check of genomic anchors in the seven assembly hits, oriented to the query."""
from base import *
from fungi import rc
import subprocess as sp
verify(d/'predictions.lock')
o=d/'results'
hits={a['id']:a for a in table(o/'contigs.tsv')}
query=next(a['joined'] for a in table(o/'parser92.tsv') if a['definition']=='primary').encode()
seq={}
for path in sorted((d/'inputs').glob('*.contigs.fa.zst')):
 rows=sp.check_output(['zstd','-dc',path]).splitlines()
 for h,x in zip(rows[::2],rows[1::2]):
  name=h.split()[0][1:].decode()
  if name not in hits:continue
  r=hits[name]
  v=x if r['strand']=='+' else rc(x)
  p=int(r['contig_start']);w=int(r['exact_bases']);j=int(r['query_start'])
  assert v[p:p+w]==query[j:j+w]
  seq[name]=v
assert set(seq)==set(hits)
# Collapse consecutive exact 30-nt matches along each alignment diagonal.
kmers=collections.defaultdict(list)
for name,v in seq.items():
 for i in range(len(v)-29):
  k=v[i:i+30];kmers[k].append((name,i,'+'));kmers[rc(k)].append((name,i,'-'))
tmp=build/'tile.txt'
tmp.write_bytes(b'\n'.join(k for k in sorted(kmers) if k<=rc(k))+b'\n')
ref=dict(fasta(92))
genome=b''.join(b'>'+n.encode()+b'\n'+x+b'\n' for n,x in ref.items())
out=sp.run([build/'match',tmp,'fasta'],input=genome,capture_output=True,check=True).stdout
diags=collections.defaultdict(list)
for line in out.decode().splitlines():
 k,n,x,_,_=line.split('\t');x=int(x)
 for name,i,st in kmers[ref[n][x:x+30]]:
  diags[name,n,st,x-i if st=='+' else x+i].append(i)
blocks=[]
for (name,n,st,off),idx in diags.items():
 idx=sorted(idx)
 for part in np.split(idx,np.where(np.diff(idx)>1)[0]+1):
  a,b=int(part[0]),int(part[-1])+30
  left,right=(off+a,off+b) if st=='+' else (off-b+30,off-a+30)
  fragment=ref[n][left:right]
  assert (fragment if st=='+' else rc(fragment))==seq[name][a:b]
  blocks.append([name,a,b,n,left,right,st,b-a])
save(o/'anchors.tsv','id oriented_start oriented_end reference start end strand length',sorted(blocks))
for row in sorted(blocks):
 if row[1]<300:print(row)
# Check whether the gap between the nearest exact upstream anchor and the
# core can be accounted for by additional canonical triplets at the same locus.
import re
primary=next(a for a in table(o/'parser92.tsv') if a['definition']=='primary')
coords=list(map(int,primary['positions'].split(',')));n=primary['contig']
dna=ref[n];extensions=[]
def extend(start,stop,extra):
 if len(extra)==0:
  if start+2<=stop-2 and dna[start:start+2]==b'GT' and dna[stop-2:stop]==b'AG':yield []
  return
 if len(extra)%3 or dna[start:start+2]!=b'GT':return
 for k in range(start+4,stop-2):
  if dna[k-2:k+5]!=b'AG'+extra[:3]+b'GT':continue
  for more in extend(k+3,stop,extra[3:]):yield [k]+more
def similarity(i,j):
 def flank(a):return dna[a-20:a]+dna[a+3:a+33]
 return sum(a==b for a,b in zip(flank(i),flank(j)))/50
for name,v in seq.items():
 if query not in v:continue
 a=v.index(query);b=a+len(query)
 same=[row for row in blocks if row[0]==name and row[3]==n and row[6]=='+']
 left=max((u for u in same if u[2]<=a),key=lambda u:u[2])
 right=min((u for u in same if u[1]>=b),key=lambda u:u[1])
 assert right[1]==b and dna[coords[-1]+3:coords[-1]+5]==b'GT' and dna[right[4]-2:right[4]]==b'AG'
 extra=v[left[2]:a]
 for path in extend(left[5],coords[0],extra):
  ordered=path+coords
  assembled=dna[left[4]:left[5]]+b''.join(dna[i:i+3] for i in ordered)+dna[right[4]:right[5]]
  assert v[left[1]:right[2]]==assembled
  identities=[similarity(i,j) for i,j in zip(ordered,ordered[1:])]
  extensions.append([name,left[1],right[2],len(assembled),n,len(ordered),','.join(map(str,path)),extra.decode(),','.join(map(str,identities[:len(path)])),min(identities[len(path):])])
save(o/'extension.tsv','id oriented_start oriented_end exact_joined_nt reference total_triplets upstream_starts upstream_bases flank_identity_to_next core_min_identity',extensions)
print('exploratory extensions',extensions)
