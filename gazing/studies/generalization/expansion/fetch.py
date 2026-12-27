from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp,hashlib,sys,csv,os
a=Path('local-data/generalization/expansion');raw=a/'raw'
def request(run):
 base=f'https://s3.amazonaws.com/logan-pub/c/{run}/{run}.contigs.fa.zst'
 p=raw/(run+'.zst')
 if not p.exists():
  tmp=p.with_suffix('.working')
  r=sp.run(['curl','--proto','=https','-fsSL','--max-filesize','52000000','--max-time','145','--retry','1','--connect-timeout','20',base,'-D',str(p)+'.hdr','-o',str(tmp)])
  if r.returncode:return print('missing',run,flush=True)
  if sp.call(['zstd','-qt',str(tmp)]):return print('failed',run,flush=True)
  h=hashlib.md5(tmp.read_bytes()).hexdigest()
  head=Path(str(p)+'.hdr').read_text()
  if ('ETag: "'+h+'"').lower() not in head.lower():return print('checksum',run,h,flush=True)
  tmp.rename(p)
 print(run,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),base,flush=True)
def prefix(run):
 e=next(x for x in csv.DictReader(open('gazing/studies/generalization/reads.tsv'),delimiter='\t') if x['run']==run and x['file_number']=='1')
 dest=raw/(run+'.0')
 if dest.exists() and dest.stat().st_size==2**22:return
 r=sp.run(['curl','--proto','=https','-fsSL','--max-filesize',str(2**22),'--range','0-4194303','--max-time','60','--connect-timeout','16',e['url'],'-D',str(raw/(run+'.h')),'-o',str(dest)])
 print(run,r.returncode,flush=True)
allruns=['SRR32648367','SRR32677535']+['SRR'+str(i) for i in range(32341091,32341165)]
if __name__=='__main__':
 with ThreadPoolExecutor(3) as ex:list(ex.map(request if sys.argv[1]=='assemblies' else prefix,allruns[:int(sys.argv[2])]))
