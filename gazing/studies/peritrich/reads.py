"""Download an exact prefix of ENA mate 1. Store bounded portions for reproducibility."""
from pathlib import Path
import subprocess,sys,concurrent.futures as cf,csv,hashlib,time
base=Path(sys.argv[1])
mb=int(sys.argv[2])
meta={r['run_accession']:r for r in csv.DictReader(open(base/'peritrich.tsv'),delimiter='\t')}
if (base/'previous.tsv').exists():
    meta.update({r['run_accession']:r for r in csv.DictReader(open(base/'previous.tsv'),delimiter='\t')})
def fetch(run):
    url='https://'+next(x for x in meta[run]['fastq_ftp'].split(';') if x.endswith('_1.fastq.gz'))
    dest=base/'inputs'/(run+'.fastq.prefix')
    n=mb*1024**2
    while not dest.exists() or dest.stat().st_size<n:
        a=dest.stat().st_size if dest.exists() else 0
        b=min(a+4*1024**2,n)
        tmp=dest.with_suffix('.tmp')
        result=subprocess.run(['curl','-fsSL','--retry-all-errors','--retry','3','--max-time','180','--range',f'{a}-{b-1}',url,'-o',tmp,'-w','%{http_code}'],capture_output=True,text=True)
        if result.returncode!=0 or result.stdout!='206' or tmp.stat().st_size!=b-a:
            raise RuntimeError((run,result.stdout,result.stderr))
        with dest.open('ab') as f:f.write(tmp.read_bytes())
        tmp.unlink()
        print(run,b//1024**2,'MiB',flush=True)
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(fetch,sys.argv[3:]))
