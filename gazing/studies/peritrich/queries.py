"""Construct positive, length/phase preserving negative, and unspliced probes."""
from util import *
root=Path(sys.argv[1])
g=random.Random(8139)
queries=defaultdict(set)
for t in sys.argv[2:]:
    target=read(root/t/'targets.tsv')
    oriented={int(k):s.decode() for k,s in records(root/t/'candidates.fa')}
    for r in target:
        i=int(r['label']);x=oriented[i]
        ex=r['exons'].split(',')
        intr=list(map(int,r['introns'].split(',')))
        a=0;starts=[]
        for h,e in zip(intr,ex):
            a+=h;starts.append(a)
            assert x[a:a+len(e)]==e
            a+=len(e)
        def add(k,s):
            if len(s)==30 and set(s)<=set('ACGT'):queries[canon(s)].add((t,i,k))
        for j in range(len(ex)-19):
            v=ex[j:j+20]
            s=''.join(v)
            add('join',s)
            copy=v.copy()
            for z in (0,1):
                el=v[z::2];g.shuffle(el);copy[z::2]=el
            if ''.join(copy)!=s:add('shuffle',''.join(copy))
            add('shift',''.join(x[u+1:u+1+len(e)] for u,e in zip(starts[j:j+20],v)))
            add('unspliced',x[starts[j]-14:starts[j]+16])
prefix='xy-' if sys.argv[2]=='X' else ''
write(root/(prefix+'probes.tsv'),'word tag label kind',[(w,*r) for w,v in sorted(queries.items()) for r in sorted(v)])
(root/(prefix+'query.txt')).write_text(''.join(w+'\n' for w in sorted(queries)))
print(len(queries))
