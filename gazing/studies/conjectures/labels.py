"""Build structural proxies after lock. No spectral ranking used."""
from common import *
import subprocess
assert (root/'blind.sha256').exists()
def s_arrays(seq):
    # Evaluate one mismatch in the ten specified bases per unit, either strand
    # (the two arms are self-reverse-complementary as a pair).
    words=set()
    for i in range(10):
        for b in 'ACGT':
            s='TCAAATTTGA'
            words.add(s[:i]+b+s[i+1:])
    starts={i for i in range(len(seq)-18) if seq[i:i+5]+seq[i+14:i+19] in words}
    units=sorted(i for i in starts if any(i+d in starts for d in [-23,-22,-21,21,22,23]))
    for a,b in groups([(i,i+19) for i in units],1500):
        yield a,b,sum(a<=x<b for x in units)
def arrays(seq):
    # Walk from each donor toward higher coordinates on the oriented sequence.
    # dp[(start,exon)] stores maximum intron count, successor and ambiguity.
    donor=[m.start() for m in re.finditer('GT',seq)]
    dp={}; arr=[]
    for i in reversed(donor):
        ends=[k for k in range(i+18,min(i+29,len(seq)+1)) if seq[k-2:k]=='AG']
        if not ends:continue
        for e in (1,2):
            choices=[(dp[k+e,3-e][0]+1,k,dp[k+e,3-e][2]) for k in ends if (k+e,3-e) in dp]
            if not choices:
                dp[i,e]=(1,ends[0],len(ends)>1)
                continue
            n,k,amb=min(choices,key=lambda z:(-z[0],z[1]))
            dp[i,e]=(n,k,amb or sum(v[0]==n for v in choices)>1)
            if n>=10:arr.append((i,n,e))
    far=-1
    for start,n,first in sorted(arr,key=lambda r:(r[0],-r[1],r[2])):
        if start<far:continue
        i=start;e=first;amb=False;exons=[];sites=[]
        for j in range(n):
            _,end,multi=dp[i,e];sites.append((i,end))
            if j<n-1:
                amb|=multi
                exons.append(seq[end:end+e])
                i=end+e;e=3-e
        far=end
        yield start,end,n,first,int(amb),exons,sites
def labels():
    s=fa('S');e=fa('E')
    put(root/'S/labels.tsv','id start end units',[(k,*r) for k,v in s.items() for r in s_arrays(v)])
    ann=collections.defaultdict(list);lens={}
    for line in next(inp.glob('Epistylis*gff3')).open():
        if line.startswith('##sequence-region'):
            _,k,a,b=line.split();lens[k]=int(b)
        if line.startswith('#') or not line.strip():continue
        f=line.split('\t')
        if f[2]=='gene':ann[f[0]].append((int(f[3])-1,int(f[4]),f[6]))
    assert all(len(e[k])==n for k,n in lens.items())
    hits=[]
    for k,ref in e.items():
        for strand,v in [('+',ref),('-',rc(ref))]:
            for a,b,n,first,amb,exons,sites in arrays(v):
                x,y=(a,b) if strand=='+' else (len(v)-b,len(v)-a)
                overlap=int(any(d==strand and min(j,y)>max(x,i) for i,j,d in ann[k]))
                hits.append((k,x,y,strand,n,first,amb,overlap,','.join(exons),','.join(str(z-w) for w,z in sites)))
    # Keep the longest parse per overlapping locus. Terminal acceptor ties use shortest length.
    from collections import defaultdict
    occupied=defaultdict(list);selected=[]
    for r in sorted(hits,key=lambda r:-r[4]):
        k,a,b=r[:3]
        if any(min(b,y)>max(a,x) for x,y in occupied[k]): continue
        occupied[k].append((a,b));selected.append(r)
    hits=sorted(selected)
    file=root/'E/structural.fa'
    file.write_text(''.join('>'+str(i)+'\n'+e[k][a:b]+'\n' for i,(k,a,b,*_) in enumerate(hits)))
    if '--portable' in sys.argv:
        family=tab(inp/'replay/families.tsv')
        assert len(family)==len(hits)
        for r,h in zip(family,hits):
            assert r['sha256']==hashlib.sha256(repr(h).encode()).hexdigest()
        put(root/'E/labels.tsv','id start end strand units first ambiguous gene exons introns family',[(*h,r['family']) for h,r in zip(hits,family)])
        return
    parent=list(range(len(hits)))
    def label(i):
        while parent[i]!=i:i=parent[i]
        return i
    cmd=['minimap2','-t','1','-x','ava-ont','-k','11','-w','5','-m','35','-c',str(file),str(file)]
    with (root/'E/families.paf').open('w') as out:subprocess.run(cmd,stdout=out,check=True)
    for line in (root/'E/families.paf').read_text().splitlines():
        t=line.split('\t');i,j=int(t[0]),int(t[5])
        if int(t[9])>=.8*int(t[10]) and min(int(t[3])-int(t[2]),int(t[8])-int(t[7]))>=.8*min(int(t[1]),int(t[6])):
            u,v=sorted([label(i),label(j)]);parent[v]=u
    put(root/'E/labels.tsv','id start end strand units first ambiguous gene exons introns family', [(*r,label(i)) for i,r in enumerate(hits)])
    print('structural labels',len(tab(root/'S/labels.tsv')),len(hits),len({label(i) for i in parent}),'families',len(lens),'gene model contigs')
if __name__=='__main__':labels()
