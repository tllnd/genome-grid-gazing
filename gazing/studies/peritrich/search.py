"""Screen DNA for background and use the same algorithm on transcript assemblies and raw reads."""
from util import *
import concurrent.futures as cf,zlib
root=Path(sys.argv[1]).resolve()
old=os.environ.get('ORIGINAL')=='1'
out=root/('comparison' if old else 'checks')
qfile=root/('combined.txt' if old else 'all.txt')
out.mkdir(exist_ok=True)
rna='ERR13669952 SRR1768423 SRR1768437 SRR6486643 SRR6486644 SRR6486645 SRR6486646 SRR6486647 SRR6486648 SRR6486649 SRR6486650 SRR6486653 SRR6486654 SRR32383935'.split()
def task(job):
    k,mode,n=job
    if mode=='genome':f=(root/'old'/(k+'.fa')) if old and k in ('E','C') else ref(root,k)
    elif mode=='contig':f=root/'inputs'/(k+'.contigs.fa.zst')
    else:f=root/'inputs'/(k+'.fastq.prefix')
    name=mode+'_'+k
    hits=out/(name+'.tsv')
    counts=out/(name+'.json')
    if counts.exists() and json.loads(counts.read_text())['size']==(f.stat().st_size if not n else n*1024**2) and json.loads(counts.read_text())['queries']==sha(qfile):return
    digest=hashlib.sha256()
    with hits.open('w') as target:
        if mode=='raw':
            remain=n*1024**2
            z=zlib.decompressobj(31)
            with f.open('rb') as raw,sp.Popen([root/'match',qfile,'fastq'],stdin=sp.PIPE,stderr=sp.PIPE,stdout=target) as p:
                while remain:
                    chunk=raw.read(min(remain,1048576))
                    assert chunk
                    digest.update(chunk);remain-=len(chunk)
                    p.stdin.write(z.decompress(chunk))
                    while z.eof:
                        chunk=z.unused_data
                        z=zlib.decompressobj(31)
                        p.stdin.write(z.decompress(chunk))
                p.stdin.close()
                meta=p.stderr.read().decode().split()
                assert p.wait()==0
            size=n*1024**2
            h=digest.hexdigest()
        else:
            with sp.Popen(['zstd','-dc',f] if f.suffix=='.zst' else ['cat',f],stdout=sp.PIPE) as cat:
                a=sp.run([root/'match',qfile,'fa'],stdin=cat.stdout,stdout=target,stderr=sp.PIPE,check=True,text=True)
                assert cat.wait()==0
                meta=a.stderr.split()
            h=sha(f);size=f.stat().st_size
    stats={'name':name,'size':size,'sha256':h,'records':int(meta[0]),'bases':int(meta[1]),'queries':sha(qfile)}
    counts.write_text(json.dumps(stats,indent=2)+'\n')
    print(name,*meta,hits.stat().st_size,flush=True)
jobs=[]
if old:rna=(root/'rna-runs.txt').read_text().split()
for item in sys.argv[2:]:
    if item=='rna':jobs.extend((r,'contig',0) for r in rna)
    elif item.startswith('dna='):jobs.extend((r,'genome',0) for r in item.split('=')[1])
    else:
        k,n=item.split('=')
        jobs.append((k,'raw',int(n)))
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(task,jobs))
