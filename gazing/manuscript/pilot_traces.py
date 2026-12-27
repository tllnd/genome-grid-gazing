"""Extract only numerical pilot results for Fig. 1, using original local pilot outputs."""
import csv
import gzip
from pathlib import Path
import sys

def traces(directory, out):
    with (directory/'peaks.tsv').open() as f:
        peaks=list(csv.DictReader(f,delimiter='\t'))
    centers={key:max((r for r in peaks if r['chr']==key),key=lambda r:float(r['audio'])) for key in ('chr20','chr21')}
    w=csv.writer(out,delimiter='\t',lineterminator='\n')
    w.writerow(['chr','center0','offset_bp','cds','DNA','audio','shuffled'])
    with gzip.open(directory/'scores.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            key=row['chr']
            if row['split']!='test' or key not in centers:continue
            off=int(float(row['center0']))-int(centers[key]['peak0'])
            if abs(off)<=1024:
                w.writerow([key,row['center0'],off,row['cds'],row['cds_dna'],row['cds_audio'],row['cds_shuffle']])

if __name__=='__main__':
    traces(Path(sys.argv[1]),sys.stdout)
