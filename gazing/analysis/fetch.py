"""Opt-in downloader for the two examples. Verify bytes before publishing locally."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import tempfile
import urllib.request

ROOT=Path(__file__).resolve().parents[1]

def fetch(item,folder,verify):
    path=folder/item['name']
    size=int(item['bytes'])
    expected=item['sha256']
    if path.exists() or verify:
        if path.stat().st_size!=size or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError(f'Mismatched input {path}, leaving it untouched')
    else:
        folder.mkdir(parents=True,exist_ok=True)
        partial=item['part']=='prefix'
        headers={'Range':f'bytes=0-{size-1}'} if partial else {}
        request=urllib.request.Request(item['url'],headers=headers)
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            tmpfile=Path(tmp)/'download'
            with urllib.request.urlopen(request,timeout=120) as response:
                if partial and (response.status!=206 or not response.headers.get('Content-Range','').startswith(f'bytes 0-{size-1}/')):
                    raise RuntimeError('Unexpected server range. Stopped before downloading full FASTQ.')
                raw=response.read(size+1)
                if len(raw)!=size or hashlib.sha256(raw).hexdigest()!=expected:
                    raise ValueError(f'Size or checksum mismatch for {path}')
                tmpfile.write_bytes(raw)
            os.link(tmpfile,path)
    print('Verified',path.name)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('study',choices=['epistylis','alternaria','campanella','all'])
    ap.add_argument('--verify-only',action='store_true')
    ap.add_argument('--inputs',type=Path,default=ROOT/'work')
    args=ap.parse_args()
    with (ROOT/'references/example-inputs.tsv').open() as f:
        for item in csv.DictReader(f,delimiter='\t'):
            if args.study in (item['study'],'all'):
                fetch(item,args.inputs,args.verify_only)
