"""Create the coordinate-only challenge from the original stage-1 Epistylis cache."""
import bisect, csv, hashlib, json, mmap, random, sys
from collections import defaultdict
from pathlib import Path

cache = Path('local-data/conjectures/stage01/E')
gff = Path('local-data/conjectures/inputs/Epistylis_hentschel_genome.gff3')
out = Path(sys.argv[1]) if len(sys.argv)>1 else Path('local-data/echo/panel.tsv')
out.parent.mkdir(parents=True,exist_ok=True)

def rows(name):
    with open(cache/(name+'.tsv')) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def digest(key):
    return hashlib.sha256(('echo01/'+key).encode()).digest()

cases = [r for r in rows('controls') if r['control']=='intron']
sites = defaultdict(list)
rna = rows('RNA')
for r in rows('labels'):
    sites[r['id']].append((int(r['start']),int(r['end'])))
assert len(cases)==len(set(r['family'] for r in cases))==109
order = sorted({r['id'] for r in cases},key=lambda k:(k!='tig00000815',digest(k)))
dev = set(order[:40])
def group(k):
    if k in order:
        return 'dev' if k in dev else 'test'
    return 'dev' if digest(k)[0]<150 else 'test'

introns=set()
prev=None
with gff.open() as f:
    for line in f:
        fields=line.rstrip().split('\t')
        if len(fields)!=9 or fields[2]!='exon':continue
        k,a,b=fields[0],int(fields[3])-1,int(fields[4])
        parent=fields[8].split('Parent=')[1].split(';')[0]
        if prev and prev[:2]==(k,parent):
            left,right=min(prev[3],b),max(prev[2],a)
            if 18<=right-left<=28:
                introns.add((k,(left+right)//512*256))
        prev=k,parent,a,b

records=[r['id'] for r in rows('records')]
head=json.loads((cache/'layout.json').read_text())['head']
w=head.index('dna_wide')
regular=defaultdict(list)
hard=defaultdict(list)
prng=random.Random(84931)
with open(cache/'windows.f32','rb') as f:
    buf=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
    v=memoryview(buf).cast('f')
    for i in range(0,len(v),len(head)):
        if v[i+2]!=256 or v[i+1]%256:continue
        k,a=records[int(v[i])],int(v[i+1])
        if any(a<y+512 and a+768>x for x,y in sites[k]):continue
        gc=round(v[i+3]*256)
        entry=(v[i+w],prng.random(),k,a,gc)
        hard[group(k),gc].append(entry)
        if (k,a) in introns:
            regular[group(k),gc].append(entry)
    v.release()
    buf.close()
for pool in regular.values():pool.sort(key=lambda q:q[1])
for pool in hard.values():pool.sort()

def write(fd,r,kind,k,pos,gc,p):
    fd.writerow([group(k),r['family'],r['label'],rna[int(r['label'])]['supported'],kind,k,pos,gc,p])

used=set()
with out.open('w') as f:
    fd=csv.writer(f,delimiter='\t',lineterminator='\n')
    fd.writerow('split family label targetRNA role id start gcCount storedDNA'.split())
    for r in cases:
        k=r['id'];a=int(r['start']);gc=round(float(r['gc'])*256)
        write(fd,r,'case',k,a,gc,r['dna'])
        n=0
        for off in range(13):
            for h in sorted({gc+off,gc-off}):
                pool=regular[group(k),h]
                while pool and n<32:
                    p,_,z,j,g=pool.pop()
                    write(fd,r,'intron',z,j,g,p)
                    used.add((z,j));n+=1
        assert n==32,(r['family'],n)
    # DFT-matched challenge panel. No repetition between or within either panel.
    for r in cases:
        k=r['id'];gc=round(float(r['gc'])*256);power=float(r['dna'])
        candidates=[]
        for h in range(gc-5,gc+6):
            pool=hard[group(k),h]
            lo=bisect.bisect_left(pool,(power-.002,))
            hi=bisect.bisect_left(pool,(power+.002,))
            candidates.extend(q for q in pool[lo:hi] if q[2:4] not in used)
        if len(candidates)<8:continue
        for p,_,z,j,g in sorted(candidates,key=lambda q:abs(q[0]-power)/.002+abs(q[4]-gc)/5)[:8]:
            write(fd,r,'hard',z,j,g,p)
            used.add((z,j))
print('Wrote',out)
