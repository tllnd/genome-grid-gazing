from base import *
from fungi import rc
import zlib,subprocess as sp,random
verify(d/'predictions.lock')
o=d/'results'
target=next(r for r in table(o/'parser92.tsv') if r['definition']=='primary')
seq=target['joined'].encode();codons=[seq[j:j+3] for j in range(0,len(seq),3)]
def queries(c):
 v=b''.join(c)
 return {v[j:j+30] for j in range(0,len(v)-29,3)}
real=queries(codons);ctrl={};rng=random.Random(20261220)
for i in range(100):
 words=queries(rng.sample(codons,len(codons)))-real
 for w in words:ctrl.setdefault(w,set()).add(i)
# Remove any 30-mer occurring contiguously in the reference, on either strand.
def canon(v):return min(v,rc(v))
r={canon(k) for k in real}
ct=collections.defaultdict(set)
for k,val in ctrl.items():
 if canon(k) not in r:ct[canon(k)].update(val)
qs=o/'queries.txt'
def write(seq):
 qs.write_bytes(b''.join(z+b'\n' for z in sorted(seq)))
write(r|set(ct))
def run(source,typ):
 with open(o/'hits.tmp','wb') as out:
  with sp.Popen([build/'match',qs,typ],stdin=sp.PIPE,stdout=out,stderr=sp.PIPE) as p:
   for block in source:p.stdin.write(block)
   p.stdin.close();err=p.stderr.read().decode().strip();assert p.wait()==0,err
 count,n=map(int,err.split())
 with open(o/'hits.tmp') as f:
  data=[x.split('\t') for x in f.read().splitlines()]
 (o/'hits.tmp').unlink()
 return count,n,data
_,_,genome=run((b'>'+k.encode()+b'\n'+x+b'\n' for k,x in fasta(92)),'fasta')
dismiss={i[0].encode() for i in genome}
print('target words',len(r),'genomic removed',len(r&dismiss),'controls',len(ct),'genomic removed',len(set(ct)&dismiss),flush=True)
r-=dismiss;write((r|set(ct))-dismiss)
def assembled(f):
 with sp.Popen(['zstd','-dc',f],stdout=sp.PIPE) as proc:
  while chunk:=proc.stdout.read(1<<20):yield chunk
  assert proc.wait()==0
def fastq(f,n):
 z=zlib.decompressobj(31)
 with f.open('rb') as stream:
  while n:
   block=stream.read(min(n,1<<20));assert block
   n-=len(block)
   while block:
    yield z.decompress(block);block=z.unused_data
    if z.eof:z=zlib.decompressobj(31)
tot=[];detail=[]
for f in sorted((d/'inputs').glob('SRR*.contigs.fa.zst')):
 runid=f.name.split('.')[0]
 modes=[('assembly',assembled(f),'fasta')]
 if len(sys.argv)>1:
  if sys.argv[1]=='available':
   entry=next(x for x in table(d/'inputs/raw.tsv') if x['id']==runid)
   size=int(entry['bytes'])
   assert sha(d/'inputs'/f'{runid}.fq.prefix')==entry['sha256']
  else:size=int(sys.argv[1])*1024**2
  modes.append(('mate1',fastq(d/'inputs'/f'{runid}.fq.prefix',size),'fastq'))
 for dtype,source,typ in modes:
  count,bp,hits=run(source,typ)
  records=set();seqs=set();win=set();control=set();q20=set()
  for word,name,start,q,rd in hits:
   w=word.encode()
   if w in r:
    records.add(name);win.add(word)
    if rd!='-':seqs.add(rd)
    if rd!='-' and int(q)>=20:q20.add(name)
    detail.append([runid,dtype,name,start,q if rd!="-" else "-",word,hashlib.sha256(rd.encode()).hexdigest()[:20] if rd!='-' else '-'])
   else:control.update(ct[w])
  row=[runid,dtype,count,bp,len(records),len(win),len(seqs),len(q20),len(control)]
  print(row,flush=True);tot.append(row)
suffix='-'+sys.argv[1] if len(sys.argv)>1 else ''
save(o/f'rna{suffix}.tsv','run evidence records bases matching_records distinct_words distinct_read_sequences Q20_records shuffled_orders_matched_of_100',tot)
save(o/f'rnaHits{suffix}.tsv','run evidence record offset min_quality word sequence_id',detail)
