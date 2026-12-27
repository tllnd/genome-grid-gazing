"""Secondary checks on structural annotations. No reads are counted from assemblies."""
from common import *
import subprocess
d=root/'E';labs=tab(d/'labels.tsv')
ex=[r['exons'].split(',') for r in labs];g=rng('RNAcontrol')
def shuffle(v,g):
    a,b=v[::2],v[1::2];g.shuffle(a);g.shuffle(b)
    w=v.copy();w[::2]=a;w[1::2]=b
    return w
def canon(s):return min(s,rc(s))
words=collections.defaultdict(set)
for i,v in enumerate(ex):
    for j in range(len(v)-19):
        sub=v[j:j+20];obs=''.join(sub);alt=''.join(shuffle(sub,g))
        assert len(obs)==30
        words[canon(obs)].add((i,0))
        if alt!=obs:words[canon(alt)].add((i,1))
query={s:owners.copy().pop() for s,owners in words.items() if len(owners)==1}
lookup={w:s for s in query for w in [s,rc(s)]}
def find(seqs):
    hits=set();n=0
    for seq in seqs:
        n+=len(seq)
        for j in range(len(seq)-29):
            w=lookup.get(seq[j:j+30])
            if w:hits.add(w)
    return hits,n
if '--portable' in sys.argv:
    import shutil
    shutil.copyfile(inp/'replay/RNA.tsv',d/'RNA.tsv')
else:
    bg,L=find(fa('E').values())
    data=subprocess.check_output(['zstd','-dc',str(inp/'SRR6486645.contigs.fa.zst')]).decode()
    rna,N=find(''.join(r.splitlines()[1:]).upper() for r in data.split('>')[1:])
    counts=[[0]*4 for _ in labs]
    for s,(i,t) in query.items():
        if s in bg:continue
        counts[i][2*t]+=1
        counts[i][2*t+1]+=int(s in rna)
    put(d/'RNA.tsv','label family eligible supported shuffled shuffled_supported',[(i,r['family'],*counts[i]) for i,r in enumerate(labs)])
    print('RNA bases',N,'30mers',[sum(v) for v in zip(*counts)],'loci',[sum(x>0 for x in v) for v in zip(*counts)],flush=True)
def orient(v):
    if len(v[0])==2:v=v[1:]
    return v[:len(v)//2*2]
def counts3(s):return [sum(s[i:i+3]=='TGA' for i in range(f,len(s)-2,3)) for f in range(3)]
def fourier(s):
    return sum((s[f::3].count(b)-s.count(b)/3)**2 for b in 'ACGT' for f in range(3))
fams={}
for i in sorted(range(len(ex)),key=lambda i:-len(ex[i])):fams.setdefault(labs[i]['family'],i)
out=[]
for key,ids in [('all',range(len(ex))),('family',list(fams.values())),('unambiguous',[i for i,r in enumerate(labs) if r['ambiguous']=='0'])]:
    seqs=[orient(ex[i]) for i in ids];g=rng(key+'TGA')
    if not seqs:continue
    def tally(seqs):
        return [sum(a) for a in zip(*(counts3(''.join(v)) for v in seqs))]
    obs=tally(seqs);samples=[]
    for j in range(2000):
        alt=[shuffle(v,g) for v in seqs]
        if not j:assert all(fourier(''.join(v))==fourier(''.join(w)) for v,w in zip(seqs,alt))
        samples.append(tally(alt))
    for f,null in enumerate(zip(*samples)):
        out.append((key,len(ids),f,sum((sum(map(len,v))-f)//3 for v in seqs),obs[f],st.fmean(null),q(null,.025),q(null,.975),(1+sum(n<=obs[f] for n in null))/2001))
        print(*out[-1])
put(d/'TGA.tsv','set n frame codons stops mean low high p_lower',out)
