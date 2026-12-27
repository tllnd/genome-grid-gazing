"""Exploratory probes for junctions with flanking sequence and quality controls."""
from util import *
root=Path(sys.argv[1])
queries=set()
for t,name in [('E','epistylis'),('C','sinica')]:
    for i,r in enumerate(read(root/'old'/(t+'.tsv'))):
        ex=r['exons'].split(',')
        for j in range(len(ex)-19):
            queries.add((canon(''.join(ex[j:j+20])),t,i,'positive'))
def insert(s,t,i,kind):
    if len(s)==30 and set(s)<=set('ACTG'):queries.add((canon(s),t,i,kind))
for t in sys.argv[2:]:
    targets=read(root/t/'targets.tsv')
    ids={r['id'] for r in targets}
    refs={}
    base=[]
    for k,s in records(ref(root,t)):
        if k in ids:refs[k]=s.decode()
        if len(s)>=256:
            mid=len(s)//2
            x=s[mid-15:mid+15].decode()
            if len(set(x))==4 and max(map(x.count,'ACGT'))<19 and len({x[j:j+4] for j in range(27)})>=18:
                base.append(canon(x))
    for j,x in enumerate(random.Random(425).sample(sorted(set(base)),min(len(set(base)),3000))):
        insert(x,t,j,'baseline')
    for r in targets:
        i=int(r['label']);s=refs[r['id']]
        a,b=int(r['start']),int(r['end'])
        if r['strand']=='-':a,b=len(s)-b,len(s)-a;s=rev(s)
        ex=r['exons'].split(',')
        z=''.join(ex)
        for c in range(0,len(s[a:b])-29,30):
            insert(s[a+c:a+c+30],t,i,'tile')
        for z0,kind in [(z,'edge'),(''.join(ex[::-1]),'reverseOrder')]:
            n=min(21,len(z0))
            if a>=30-n:insert(s[a-(30-n):a]+z0[:n],t,i,kind)
            if b+30-n<=len(s):insert(z0[-n:]+s[b:b+(30-n)],t,i,kind)
    print(t,len(targets),len(base),flush=True)
write(root/'extra.tsv','word tag label kind',sorted(queries))
allwords=sorted({w[0] for w in queries}|set((root/'query.txt').read_text().split()))
(root/'all.txt').write_text(''.join(x+'\n' for x in allwords))
print(len(allwords))
