from base import *
from fungi import rc
from difflib import SequenceMatcher
import subprocess as sp
verify(d/'predictions.lock')
o=d/'results';source=d/'inputs'
r=next(z for z in table(o/'parser92.tsv') if z['definition']=='primary')
q=r['joined'].encode()
matches=table(o/'rnaHits.tsv')
records=[]
for path in sorted(source.glob('*.zst')):
 run=path.name.split('.')[0]
 ids={x['record'] for x in matches if x['run']==run}
 contigs=sp.check_output(['zstd','-dc',path]).splitlines()
 assert len(contigs)%2==0
 for head,s in zip(contigs[::2],contigs[1::2]):
  assert head.startswith(b'>')
  name=head.split()[0][1:].decode()
  if name not in ids:continue
  length,start,a,st=max((m.size,m.a,m.b,strand) for strand,v in [('+',s),('-',rc(s))] for m in [SequenceMatcher(None,q,v,autojunk=False).find_longest_match()])
  records.append([run,name,len(s),st,start,start+length,a,length])
save(o/'contigs.tsv','run id contig_size strand query_start query_end contig_start exact_bases',records)
print([(z[0],z[-1]) for z in records])
