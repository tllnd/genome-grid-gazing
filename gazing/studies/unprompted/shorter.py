"""Reduce the original minimum by exactly one. Verify all original calls as a check."""
from common import *
import subprocess as sp
folder=d/'short';folder.mkdir(exist_ok=True)
base=(s.parent/'arrays/scan.cpp').read_text()
assert base.count('p.n>=10')==1
(folder/'scan.cpp').write_text(base.replace('p.n>=10','p.n>=9'))
(folder/'kernel.f64').write_bytes((d/'75.f64').read_bytes())
sp.run(['clang++','-O3','-std=c++17','-ffp-contract=off',folder/'scan.cpp','-o',folder/'scan'],check=True)
code=bytes('TCAG'.index(chr(i)) if chr(i) in 'TCAG' else 4 for i in range(256))
out=[]
for t in 'EC':
    with sp.Popen([folder/'scan',folder,'E'],stdin=sp.PIPE) as sub:
        for k,z in seqs(t).items():
            sub.stdin.write((k+' '+str(len(z))+'\n').encode()+z.encode().translate(code))
        sub.stdin.close()
        assert sub.wait()==0
    kept=[];seen=defaultdict(list)
    for r in sorted(read(folder/'E-paths.tsv'),key=lambda r:-int(r['units'])):
        k=r['id'];a,b=int(r['start']),int(r['end'])
        if any(min(b,y)>max(a,x) for x,y in seen[k]):continue
        seen[k].append((a,b));kept.append((k,a,b,r['strand'],int(r['units'])))
    before={(r['record'],int(r['start0']),int(r['end0']),r['strand'],int(r['units'])) for r in refs(t)}
    print(t,len(kept),len(before),len(before-set(kept)))
    for k,a,b,strand,n in sorted(kept):
        if (k,a,b,strand,n) in before:continue
        hits=[(m,str(i)) for m,i,h,x,y in old(t) if h==k and max(a-(x+y)//2,(x+y)//2-b+1,0)<=128]
        out.append((t,k,a+1,b,strand,n,','.join(i for m,i in hits if m=='echo'),','.join(i for m,i in hits if m=='direct')))
    print('check', [x for x in out if x[0]==t and x[1]=='tig00006112'][:8])
write(d/'nine.csv','species record start1 end1 strand units echo_rank direct_rank',out)
