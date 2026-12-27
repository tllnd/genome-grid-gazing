from util import *
import concurrent.futures as cf
root=Path(sys.argv[1])/'inputs'
root.mkdir(parents=True,exist_ok=True)
def get(i):
    p=root/(i+'.contigs.fa.zst')
    if p.exists() and not sp.run(['zstd','-q','-t',p],stderr=sp.DEVNULL).returncode:return
    url=f'https://s3.amazonaws.com/logan-pub/c/{i}/{p.name}'
    tmp=p.with_suffix('.tmpz')
    z=sp.run(['curl','-sLSf','--retry','2','--max-time','240','-o',tmp,'-w','%{http_code} %{size_download}',url],capture_output=True,text=True)
    print(i,z.stdout,z.stderr[:60],flush=True)
    if z.returncode==0:
        sp.run(['zstd','-q','-t',tmp],check=True)
        tmp.replace(p)
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(get,sys.argv[2:]))
