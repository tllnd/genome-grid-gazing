"""Download original reference files or check the pinned files in an existing cache."""
from screen import here,sys,Path,rows,hashlib,subprocess
import time
root=Path(sys.argv[1])/'input'
root.mkdir(parents=True,exist_ok=True)
for r in rows(here/'sources.tsv'):
    dest=root/r['file']
    def ok(p):return p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256']
    if dest.exists():
        if not ok(dest):raise ValueError(f'Existing file has changed: {dest}. Check sources.tsv.')
        print(dest,'verified')
        continue
    tmp=dest.with_suffix(dest.suffix+'.part')
    for query in ('','?download=1','?source=archive'):
        res=subprocess.run(['curl','-fLsS','--retry','2','--max-time','360','-o',tmp,r['url']+query])
        if res.returncode==0 and ok(tmp):
            tmp.replace(dest)
            break
        time.sleep(2)
    if not ok(dest):raise ValueError('Failed checksum or download: '+str(dest))
    print(dest,'verified')
