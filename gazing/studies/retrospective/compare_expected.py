"""Compare readable outputs after regeneration in a fresh extraction."""
from pathlib import Path
import csv,math
r=Path(__file__).resolve().parents[3]
files=sorted((r/'expected').glob('*.tsv'))
assert len(files)>10,'Use a fresh extraction of the complete evidence archive.'
for file in files:
 def rows(p):
  with p.open() as f:return list(csv.reader(f,delimiter='\t'))
 for i,(x,y) in enumerate(zip(rows(file),rows(r/'local-data/retrospective/data'/file.name),strict=True)):
  for a,b in zip(x,y,strict=True):
   if a==b:continue
   try:assert math.isclose(float(a),float(b),abs_tol=1.e-6,rel_tol=1.e-6)
   except Exception:raise AssertionError((file.name,i,a,b))
print('Matched',len(files),'expected tables.')
