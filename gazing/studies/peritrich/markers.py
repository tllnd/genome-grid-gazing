"""Check assembly labels against a public ribosomal marker panel. No species calls."""
from util import *
root=Path(sys.argv[1]).resolve()
out=root/'ssu'
out.mkdir(exist_ok=True)
def entries(f):
    return {v.split()[0]:v for v in f.read_text().split('>')[1:]}
runs=['SRR23937117','SRR1768423','SRR36166453','SRR6486650','SRR36166457','SRR6486646']
with (out/'fragments.fa').open('w') as fo:
    for run in runs:
        file=root/'inputs'/(run+'.contigs.fa.zst')
        pa=out/(run+'.paf')
        if not pa.exists():
            with sp.Popen(['zstd','-dc',file],stdout=sp.PIPE) as p,pa.open('w') as f:
                sp.run(['minimap2','-c','-t','3','-k','13','-w','5','-N','15','-p','.5','-s','55',root/'ssu.fa','-'],stdin=p.stdout,stdout=f,stderr=sp.DEVNULL,check=True)
                assert p.wait()==0
        good={l[0] for line in pa.read_text().splitlines() if int((l:=line.split('\t'))[10])>=120 and int(l[9])/int(l[10])>=.85}
        for name,b in records(file):
            if name in good:fo.write('>'+name+'\n'+b.decode()+'\n')
ref=entries(root/'ref18.fa')
assert set(ref)==set((root/'ssuid.txt').read_text().split())-{'KFLC00000000.1'} and len(ref)==1053
with (out/'panel.paf').open('w') as fo:
    sp.run(['minimap2','-c','-t','3','-k','13','-w','5','-N','40','-p','.85','-f','5000','-s','70',root/'ref18.fa',out/'fragments.fa'],stdout=fo,check=True)
hits=defaultdict(list)
for line in (out/'panel.paf').read_text().splitlines():
    a=line.split('\t')
    score=int(next(v.split(':')[-1] for v in a[12:] if v.startswith('AS:i:')))
    matches=int(a[9]);length=int(a[10])
    hits[a[0]].append((score,matches,length,round(100*matches/length,2),a[5],ref[a[5]].splitlines()[0][len(a[5])+1:].strip()))
results=[]
for k,v in sorted(hits.items()):
    h=sorted(v,reverse=True)
    print(k,h[0][:5],h[0][-1][:44])
    for i,r in enumerate(h):results.append((k,i+1,*r))
write(root/'markers.tsv','contig rank score matches aligned pct accession description',results)
