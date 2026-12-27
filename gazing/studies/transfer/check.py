import csv,sys,math
from pathlib import Path
def same(x,y):
    if x==y:return True
    try:return math.isclose(float(x),float(y),rel_tol=1e-7,abs_tol=1e-9)
    except ValueError:return False
def rows(path):
    with path.open() as f:return list(csv.reader(f,delimiter="\t"))
out=Path("local-data/transfer")
expect=Path("expected")
files=list(expect.glob("*.tsv"))
if len(files)!=11:sys.exit("Run this check in the standalone archive root")
for f in sorted(files):
    a,b=rows(f),rows(out/f.name)
    if len(a)!=len(b):sys.exit(f"Row count mismatch {f.name}")
    for i,(s,t) in enumerate(zip(a,b)):
        if len(s)!=len(t) or not all(same(x,y) for x,y in zip(s,t)):sys.exit(f"{f.name} disagrees at row {i+1}")
    print("Verified",f.name,len(a)-1)
