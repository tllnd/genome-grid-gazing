"""Macronuclear chromosome membership comes from ENA, sequences from NCBI."""
import gzip, xml.etree.ElementTree as et,subprocess,concurrent.futures as cf,sys,time,threading
from pathlib import Path
root=Path(sys.argv[1])
parts=root/'znparts'
parts.mkdir(exist_ok=True)
if not (root/'zarchive').exists():
    subprocess.run(['curl','-fsSL','--retry','2','-o',root/'zarchive','https://www.ebi.ac.uk/ena/browser/api/xml/GCA_978021595.1?download=true&gzip=true'],check=True)
items=sorted(t.attrib['accession'] for t in et.fromstring(gzip.open(root/'zarchive').read()).iter('CHROMOSOME') if t.findtext('NAME')!='MT')
assert len(items)==len(set(items))==11479
lock=threading.Lock()
def fetch(i):
    batch=items[i:i+150]
    f=parts/f'part{i:05d}.fa'
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id='+','.join(batch)+'&rettype=fasta&retmode=text'
    for trial in range(5):
        if not f.exists() or trial:
            with lock:time.sleep(.42)
            r=subprocess.run(['curl','--compressed','-fsSL','--max-time','90','-o',f,url])
            if r.returncode:time.sleep(3+trial*3);continue
        a=f.read_text().split('>')[1:]
        if [t.split()[0] for t in a]==batch and all('Zoothamnium niveum' in t.splitlines()[0] and len(t.splitlines())>1 for t in a):
            print(i,len(a),flush=True)
            return f
        time.sleep(3)
    raise RuntimeError(i)
with cf.ThreadPoolExecutor(3) as pool: fs=list(pool.map(fetch,range(0,len(items),150)))
out=root/'inputs/Z.fa'
with out.open('w') as fo:
    for f in fs:
        for t in f.read_text().split('>')[1:]:
            lines=t.splitlines()
            fo.write('>'+lines[0].split()[0]+'\n'+''.join(lines[1:]).upper()+'\n')
print(out,out.stat().st_size)
