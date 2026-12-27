"""Check or fetch only the five references and five CGmaps consumed by this study."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from stage import HERE,ROOT,DATA,digest,rows,one
from index_refs import prepare
fetch='--fetch' in sys.argv
tags={'1','92','119','153','186'}
pins={p:h for h,p in (x.split(None,1) for x in (HERE/'inputs.sha256').read_text().splitlines())}
for p in ['gazing/studies/generalization/'+f for f in ['targets.tsv','compact.tsv']]+['local-data/conjectures/stage01/E/labels.tsv']+['local-data/generalization/splits/'+k+'.tsv' for k in tags]:
 if pins[p]!=digest(ROOT/p,'sha256'):raise ValueError(p)
targets={x['gg']:x for x in rows('targets.tsv') if x['gg'] in tags}
e=targets['1']['reference']
one(dict(path='../conjectures/inputs/'+Path(e).name,max_MiB='50',algorithm='sha256',checksum=pins[e],url='https://figshare.com/ndownloader/files/64130725'),fetch)
files=[]
for r in rows('compact.tsv'):
 if r['gg'] not in tags:continue
 if (str(DATA/r['path'])==str(ROOT/targets[r['gg']]['reference']) or
     (r['gg'] in {'92','186','153'} and r['path'].endswith('_assembly_report.txt')) or
     (r['gg']=='119' and r['kind']=='methylation' and any(w in r['path'] for w in ['DMSO','untreated','WGBS']))):
  files.append(r)
assert len(files)==12
for r in files:one(r,fetch)
for k,t in targets.items():
 seq=prepare(t)
 expected={r['contig']:int(r['bases']) for r in rows(DATA/'splits'/f'{k}.tsv')}
 assert seq==expected, k
 print('reference',k,len(seq),sum(seq.values()))
