"""Build DNA targets and evaluate fixed ranked lists after scoring."""
from util import *
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(here.parent/'conjectures'))
def evaluate(t):
    out=root/t
    layout=json.loads((out/'layout.json').read_text())
    assert all(sha(out/(m+'.tsv'))==layout['rank_'+m] for m in ('dna','echo'))
    (out/'blind.sha256').write_text(''.join(layout['rank_'+m]+'  '+m+'.tsv\n' for m in ('echo','dna')))
    os.environ.update(ROOT=str(out),INPUT=str(root/'inputs'))
    from labels import arrays
    src=read(root/(t+'-paths.tsv'))
    ids={r['id'] for r in src}
    refs={k:s.decode() for k,s in records(ref(root,t)) if k in ids} if ids else {}
    assert len(refs)==len(ids)
    occupied=defaultdict(list)
    raw=[]
    for k,seq in refs.items():
        for strand,s in [('+',seq),('-',rev(seq))]:
            for mt in re.finditer('[ACGT]+',s):
                for a,b,n,e,amb,ex,intr in arrays(mt[0]):
                    a+=mt.start();b+=mt.start()
                    x,y=(a,b) if strand=='+' else (len(seq)-b,len(seq)-a)
                    raw.append((k,x,y,strand,n,e,amb,','.join(ex),','.join(str(j-i) for i,j in intr),s[a:b]))
    assert sorted(r[:6] for r in raw)==sorted((r['id'],int(r['start']),int(r['end']),r['strand'],int(r['units']),int(r['first'])) for r in src)
    kept=[]
    for r in sorted(raw,key=lambda x:-x[4]):
        k,a,b=r[:3]
        if any(a<y and x<b for x,y in occupied[k]):continue
        occupied[k].append((a,b));kept.append(r)
    kept.sort()
    fa=out/'candidates.fa'
    fa.write_text(''.join(f'>{i}\n{r[-1]}\n' for i,r in enumerate(kept)))
    parent=list(range(len(kept)))
    def group(i):
        while parent[i]!=i:i=parent[i]
        return i
    edges=[]
    if kept:
        with sp.Popen(['minimap2','-t','1','-x','ava-ont','-k','11','-w','5','-m','35','-c',fa,fa],stdout=sp.PIPE,stderr=sp.DEVNULL,text=True) as p:
            for line in p.stdout:
                f=line.split('\t')
                if int(f[9])>=.8*int(f[10]) and min(int(f[3])-int(f[2]),int(f[8])-int(f[7]))>=.8*min(int(f[1]),int(f[6])):
                    i,j=int(f[0]),int(f[5]);u,v=sorted((group(i),group(j)))
                    parent[v]=u
                    if i!=j:edges.append((i,j,int(f[9]),int(f[10])))
            assert p.wait()==0
    write(out/'edges.tsv','a b matches aligned',edges)
    labels=[(i,*r[:-1],group(i)) for i,r in enumerate(kept)]
    write(out/'targets.tsv','label id start end strand units first ambiguous exons introns family',labels)
    with (root/(t+'-spans.tsv')).open() as f:
        next(f)
        mx=max(int(r.rsplit('\t',1)[1]) for r in f)
    result={'tag':t,'loci':len(kept),'families':len(set(map(group,parent))),'maxUnits':mx,'long':sum(r[4]>=21 for r in kept),'ambiguous':sum(r[6] for r in kept)}
    hits=[]
    for method in ('echo','dna'):
        calls=read(out/(method+'.tsv'))
        assert len(calls)==100
        for pad in (128,0):
            used=set()
            for r in calls:
                z=int(r['start'])+int(r['width'])//2
                choices=[]
                for i,(k,a,b,*_) in enumerate(kept):
                    gap=max(a-z,z-b+1,0)
                    if k==r['id'] and gap<=pad and i not in used:choices.append((gap,abs(a+b-1-2*z),i))
                if choices:
                    gap,_,i=min(choices)
                    hits.append((method,pad,r['rank'],i,group(i),gap));used.add(i)
            result[method+str(pad)]=[len(used),len(set(map(group,used)))]
    write(out/'matches.tsv','method margin rank label family distance',hits)
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)
for tag in sys.argv[2:]:evaluate(tag)
