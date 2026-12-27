"""Slow independent implementation of the C. sinica structural search."""
from screen import files,here,rows
import os, sys
from pathlib import Path
root=Path(sys.argv[1]).resolve()
os.environ.update(ROOT=str(root/'C'),INPUT=str(root/'input'))
sys.path.insert(0,str(here.parent/'conjectures'))
from labels import arrays,rc
seqs,_,layout=files(root,'C')
assert layout['called']==layout['bases']
full=[]
for k,s in seqs.items():
    for d,v in [('+',s),('-',rc(s))]:
        for a,b,n,e,amb,ex,sites in arrays(v):
            x,y=(a,b) if d=='+' else (len(v)-b,len(v)-a)
            full.append((k,x,y,d,n,e,amb,','.join(ex),','.join(str(j-i) for i,j in sites)))
independent=sorted(full)
original=[(r['id'],int(r['start']),int(r['end']),r['strand'],int(r['units']),int(r['first']),int(r['ambiguous']),r['exons'],r['introns']) for r in rows(root/'C/targets.tsv')]
assert independent==original
print('All',len(original),'structural parses verified on complete contigs in Python.')
