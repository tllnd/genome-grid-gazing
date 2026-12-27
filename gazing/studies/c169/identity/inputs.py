"""Verify the frozen public inputs. Optional fetch sends only public URLs/accessions."""
from common import *
import sys
def verify(fetch=False):
    from urllib.request import urlopen
    from shutil import copyfileobj
    folder=Path(__file__).parent
    refs.mkdir(parents=True,exist_ok=True)
    for row in load(folder/'references.tsv'):
        path=(base/'input' if row['source']=='C169' else refs)/row['file']
        if not path.exists() and fetch:
            tmp=path.with_suffix(path.suffix+'.partial')
            with urlopen(row['url'],timeout=180) as source,tmp.open('wb') as dest:copyfileobj(source,dest)
            with tmp.open('rb') as f:
                if hashlib.file_digest(f,'sha256').hexdigest()!=row['sha256']:raise ValueError('Release mismatch for '+path.name)
            tmp.rename(path)
        with path.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=row['sha256']:raise ValueError('Release mismatch for '+path.name)
    path=refs/'historical.fa'
    clones=load(folder/'clones.tsv')
    if not path.exists() and fetch:
        ids=','.join(r['accession'] for r in clones)
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id='+ids
        with urlopen(url,timeout=90) as response:data=response.read()
        tmp=refs/'historical.partial'
        tmp.write_bytes(data)
        records=dict(fasta(tmp))
        assert all(hashlib.sha256(records[r['accession']].encode()).hexdigest()==r['sha256'] for r in clones)
        tmp.rename(path)
    records=dict(fasta(path))
    for r in clones:assert hashlib.sha256(records[r['accession']].encode()).hexdigest()==r['sha256']
    print('Public inputs verified')
if __name__=='__main__':verify('--fetch' in sys.argv)
