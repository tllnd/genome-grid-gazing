"""Optional bounded download for the follow-up, separate from the initial screen."""
from common import *
import subprocess as sp,concurrent.futures as cf
run='SRR38064071';unit=4*1024**2
mate=2 if len(sys.argv)>4 and sys.argv[4]=='2' else 1
base=d/('ext' if mate==1 else 'ext2');base.mkdir(exist_ok=True)
url='https://'+next(r['fastq_ftp'] for r in read(src/'previous.tsv') if r['run_accession']==run).split(';')[mate-1]
file=base/f'mate{mate}.gz'
if not file.exists():file.write_bytes((src/'inputs'/(run+'.fastq.prefix')).read_bytes() if mate==1 else b'')
assert file.stat().st_size%unit==0
def get(i):
    tmp=base/('chunk-%04d'%i)
    if not tmp.exists() or tmp.stat().st_size!=unit:
        subfiles=[]
        for j in range(4):
            a=i*unit+j*1024**2
            piece=base/('block-%04d-%d'%(i,j))
            if not piece.exists() or piece.stat().st_size!=1024**2:
                r=sp.run(['curl','-fsSL','--retry','3','--retry-all-errors','--max-time','35','--range',f'{a}-{a+1024**2-1}','-o',piece,'-w','%{http_code}',url],capture_output=True,text=True)
                if r.returncode or r.stdout!='206' or piece.stat().st_size!=1024**2:raise RuntimeError((i,j,r.stderr,r.stdout))
            subfiles.append(piece)
        tmp.write_bytes(b''.join(piece.read_bytes() for piece in subfiles))
        for piece in subfiles:piece.unlink()
    return tmp
with cf.ThreadPoolExecutor(5) as pool:
    for tmp in pool.map(get,range(file.stat().st_size//unit,int(sys.argv[3])//4)):
        with file.open('ab') as fp:fp.write(tmp.read_bytes())
        tmp.unlink();print(file.stat().st_size//1024**2,'MiB',flush=True)
