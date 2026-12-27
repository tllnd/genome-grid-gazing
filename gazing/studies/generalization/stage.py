"""Stage only compact public reference/metadata files. No scoring, bulk reads or model imports."""
import argparse, csv, hashlib, os, shutil, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / 'local-data' / 'generalization'
MIB = 1024**2
RESERVE = 14 * 1024**3

def rows(file):
    with open(HERE/file, newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')

def digest(p, algo):
    with p.open('rb') as f:
        return hashlib.file_digest(f, algo).hexdigest()

def one(r, fetch):
    path = DATA / r['path']
    limit = int(r['max_MiB']) * MIB
    if not path.is_file():
        if not fetch:
            raise FileNotFoundError(path)
        path.parent.mkdir(exist_ok=True,parents=True)
        if shutil.disk_usage(DATA).free < RESERVE + limit:
            raise RuntimeError('Disk reserve reached, stopping before transfer.')
        part = path.with_name(path.name + '.part')
        if part.exists():
            raise FileExistsError('Check incomplete transfer '+str(part))
        try:
            subprocess.run(['curl','-fsSL','--proto','=https','--retry','2','--connect-timeout','18',
                '--max-time','360','--max-filesize',str(limit),'--limit-rate','3M',
                r['url'],'-o',str(part)],check=True)
            if digest(part, r['algorithm']) != r['checksum']:
                raise ValueError('Source checksum mismatch for '+str(path))
            os.link(part, path)
        finally:
            part.unlink(missing_ok=True)
    if digest(path, r['algorithm']) != r['checksum']:
        raise ValueError('Existing file checksum mismatch for '+str(path))
    print('verified', r['path'], path.stat().st_size, flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fetch',action='store_true',help='Download missing compact files only, never reads or gnomAD VCFs')
    args=ap.parse_args()
    bad=[]
    for r in rows('compact.tsv'):
        try:
            one(r,args.fetch)
        except (OSError,ValueError,subprocess.CalledProcessError) as err:
            print(err,file=sys.stderr,flush=True)
            bad.append(r['path'])
    if bad:
        sys.exit('Missing or invalid: '+', '.join(bad))
if __name__=='__main__':
    main()
