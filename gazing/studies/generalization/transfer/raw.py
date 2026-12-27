"""Request a bounded, reproducible, unpaired mate-1 sample for junction checking."""
from base import *
import subprocess as sp,concurrent.futures as cf
verify(d/'predictions.lock')
mode=sys.argv[1]
manifest=d/'inputs/raw.tsv'
pinned={r['id']:r for r in table(manifest)} if mode=='replay' else {}
if mode!='replay' and manifest.exists():raise FileExistsError('Prefix hashes already recorded')

def get(r):
 acc=r['run_accession']
 assert acc in {'SRR11922314','SRR11922315','SRR11922316'} and 'z7' in r['sample_title'].lower()
 url='https://'+next(u for u in r['fastq_ftp'].split(';') if u.endswith('_1.fastq.gz'))
 path=d/'inputs'/f'{acc}.fq.prefix'
 if mode=='replay':size=int(pinned[acc]['bytes'])
 elif mode=='record':size=path.stat().st_size
 else:size=int(mode)*1024**2
 assert 0<size<=256*1024**2
 while True:
  a=path.stat().st_size if path.exists() else 0
  if a>=size:break
  b=min(a+2*1024**2,size)
  tmp=path.with_suffix('.part')
  h=path.with_suffix('.hdr')
  code=sp.check_output(['curl','-fsSL','--max-filesize',str(b-a),'--retry-all-errors','--retry','2','--max-time','30','--range',f'{a}-{b-1}',url,'-o',tmp,'-D',h,'-w','%{http_code}'],text=True)
  assert code=='206' and tmp.stat().st_size==b-a and f'bytes {a}-{b-1}/' in h.read_text()
  with path.open('ab') as f:f.write(tmp.read_bytes())
  tmp.unlink();h.unlink()
  print(acc,b//1024**2,flush=True)
 assert path.stat().st_size==size
 if mode=='replay':assert sha(path)==pinned[acc]['sha256'] and url==pinned[acc]['source']
 return [acc,size,sha(path),url]
with cf.ThreadPoolExecutor(1) as pool:
 rows=list(pool.map(get,table(d/'inputs/fastq.tsv')))
 if mode!='replay':save(manifest,'id bytes sha256 source',rows)
