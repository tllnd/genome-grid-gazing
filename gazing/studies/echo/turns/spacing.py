"""Save only spacing counts for existing representative intervals, never raw exon bases."""
from pathlib import Path
import csv,collections,sys
base=Path(__file__).resolve().parent
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
labs=read(sys.argv[1])
panel=read(base.parent/'panel.tsv')
with open(sys.argv[2],'w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('split family label startGap count'.split())
    for row in panel:
        if row['role']!='case':continue
        lab=labs[int(row['label'])]
        assert lab['family']==row['family'] and lab['id']==row['id']
        length=list(map(int,lab['introns'].split(',')))
        ex=list(map(len,lab['exons'].split(',')))
        assert len(ex)==len(length)-1
        assert all(a+b==3 for a,b in zip(ex,ex[1:]))
        # Start of intron i to start of i+2. The last pair must finish at a real third intron.
        steps=collections.Counter(length[i]+ex[i]+length[i+1]+ex[i+1] for i in range(len(length)-2))
        for gap,n in sorted(steps.items()):w.writerow([row['split'],row['family'],row['label'],gap,n])
