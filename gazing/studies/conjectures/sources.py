"""Record the files used to build the analysis. Run once in the original checkout."""
from common import *
import datetime,subprocess
urls={}
for b in ['GCF_000163055.2_ASM16305v2','GCA_045613865.1_ASM4561386v1']:
    for f in inp.glob(b+'*gz'):
        urls[f.name]='https://ftp.ncbi.nlm.nih.gov/genomes/all/'+ '/'.join([b[:3],b[4:7],b[7:10],b[10:13],b,f.name])
for f in ['wgEncodeGencodeCompV44.txt.gz','rmsk.txt.gz']:
    urls[f]='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/'+f
for f,i in [('Epistylis_hentscheli_genome.fasta','64130725'),('Epistylis_hentschel_genome.gff3','64132657')]:
    urls[f]='https://figshare.com/ndownloader/files/'+i
urls['SRR6486645.contigs.fa.zst']='https://s3.amazonaws.com/logan-pub/c/SRR6486645/SRR6486645.contigs.fa.zst'
for f in (inp/'dependencies').glob('*.whl'):urls['dependencies/'+f.name]='https://pypi.org/project/'+f.name.split('-')[0]+'/'+f.name.split('-')[1]+'/'
def sha(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
data=[]
for name,url in sorted(urls.items()):
    f=inp/name
    data.append([name,f.stat().st_size,sha(f),datetime.datetime.fromtimestamp(f.stat().st_mtime,datetime.timezone.utc).isoformat(),url])
put(src/'sources.tsv','name bytes sha256 file_mtime_utc url',data)
print(sum(r[1] for r in data))
paths=[*sorted((inp/'replay').glob('*')),*sorted(inp.glob('GC*gz')),*sorted(inp.glob('Epistylis*'))]
put(src/'inputs.tsv','name bytes sha256',[(f.relative_to(inp),f.stat().st_size,sha(f)) for f in paths])
