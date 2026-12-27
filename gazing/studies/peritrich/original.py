"""Re-evaluate the two original species with exact per-locus joined 30-mers."""
from util import *
d=Path(sys.argv[1]);old=d/'old'
genomes=Path(sys.argv[2])
allq=[]
for t in ['E','C']:
    source=genomes/(t+'.fa')
    assert sha(source)=={'E':'106826d0dbd410bf71564b68f7dc44ec4ff6697ac530fe93a690fa638b53518b','C':'a27b6080e1138362e2c289b03f8ef8f1adfbe223020299bdfb9b94739d84bfe6'}[t]
    seqs={v.split()[0]:''.join(v.splitlines()[1:]).upper() for v in source.read_text().split('>')[1:]}
    with (old/(t+'.fa')).open('w') as f:
        for k,s in seqs.items():f.write(f'>{k}\n{s}\n')
    rows=read(old/(t+'.tsv'))
    g=random.Random(int(hashlib.sha256(b'84931/RNAcontrol').hexdigest(),16))
    words=defaultdict(set)
    for i,row in enumerate(rows):
        ex=row['exons'].split(',')
        for j in range(len(ex)-19):
            sub=ex[j:j+20];obs=''.join(sub)
            a,b=sub[::2],sub[1::2];g.shuffle(a);g.shuffle(b)
            v=sub.copy();v[::2]=a;v[1::2]=b;alt=''.join(v)
            words[canon(obs)].add((i,'join'))
            if alt!=obs:words[canon(alt)].add((i,'shuffle'))
    for w,owners in sorted(words.items()):
        if len(owners)==1:allq.append((w,t,*next(iter(owners))))
write(d/'original-probes.tsv','word tag label kind',allq)
q={w for w,*_ in allq}|{r['word'] for p in ('probes.tsv','xy-probes.tsv') for r in read(d/p)}
(d/'combined.txt').write_text(''.join(s+'\n' for s in sorted(q)))
rna='ERR13669952 SRR1768423 SRR1768437 SRR6486643 SRR6486644 SRR6486645 SRR6486646 SRR6486647 SRR6486648 SRR6486649 SRR6486650 SRR6486653 SRR6486654 SRR32383935 SRR6486651 SRR6486652 SRR10512982 SRR38064070 SRR38064071'.split()
rna.extend('SRR'+str(i) for i in range(38054590,38054605) if i not in (38054595,38054597))
assert all((d/'inputs'/(r+'.contigs.fa.zst')).exists() for r in rna)
(d/'rna-runs.txt').write_text('\n'.join(rna)+'\n')
print(len(q),'probes',len(rna),'assemblies')
