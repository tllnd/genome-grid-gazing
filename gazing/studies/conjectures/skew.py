from common import *
from bisect import bisect_left as bi
d=root/'S';seqs=fa('S')
if (d/'Pfam.tbl').exists():
    hits={l.split()[0] for l in open(d/'Pfam.tbl') if l.strip() and not l.startswith('#')}
    (d/'pfam.txt').write_text(''.join(x+'\n' for x in sorted(hits)))
else:hits=set((d/'pfam.txt').read_text().split())
print(len(hits),'genes with Pfam hits')
sites=collections.defaultdict(list);genes=collections.defaultdict(list)
for i,r in enumerate(tab(d/'labels.tsv')):sites[r['id']].append((int(r['start']),int(r['end']),i))
for r in tab(d/'genes.tsv'):genes[r['id']].append((int(r['start']),int(r['end']),int(r['strand']),r['name']))
prefix=set('TC CT CC CG AC GT GC GG'.split())
rows=[];stats=[]
for mode in ['all','Pfam']:
    g=rng('skew'+mode);rot=[[] for _ in range(2000)];matched=[];pairs=[];obs=[]
    for k,loci in sites.items():
        s=seqs[k];n=len(s);ge=sorted(genes[k]);mask=bytearray(n)
        for a,b,i in loci:mask[max(0,a-1000):b+1000]=bytes([1])*(min(n,b+1000)-max(0,a-1000))
        gc=set()
        for x,y,strand,name in ge:
            if mode!='all' and name not in hits:continue
            v=s[x:y] if strand==1 else rc(s[x:y])
            for j in range(2,len(v),3):
                if v[j-2:j] in prefix and v[j] in 'GC':
                    p=x+j if strand==1 else y-j-1
                    if not mask[p]:gc.add(p)
        ix=sorted(gc);sums=[0]
        for p in ix:sums.append(sums[-1]+(1 if s[p]=='G' else -1))
        def data(a,b):
            if a<6000 or b+6000>n:return 'edge'
            u,v,w,z=(bi(ix,p) for p in [a-6000,a-1000,b+1000,b+6000])
            if min(v-u,z-w)<50:return 'sparse'
            return (sums[z]-sums[w])/(z-w)-(sums[v]-sums[u])/(v-u),v-u,z-w
        def profile(a,b):
            v=s[a-6000:a-1000]+s[b+1000:b+6000]
            return ((v.count('G')+v.count('C'))/10000,min(a,n-b)/n)
        gaps=[((a[1]+b[0])//2,a[2],b[2]) for a,b in zip(ge,ge[1:]) if a[1]<b[0]]
        good=[]
        for a,b,i in loci:
            r=data(a,b)
            if isinstance(r,str):
                rows.append([mode,i,k,a,b,r]+['NA']*6);continue
            obs.append(r[0]);good.append((a,b));c,e=profile(a,b)
            L=max((u[1],u[2]) for u in ge if u[1]<=a)[1]
            R=min((u[0],u[2]) for u in ge if u[0]>=b)[1]
            pool=[]
            for m,l,h in gaps:
                if (l,h)!=(L,R):continue
                x=m-(b-a)//2;y=x+b-a
                if x<6000 or y+6000>n or any(mask[x:y]):continue
                t=data(x,y)
                if isinstance(t,str):continue
                C,E=profile(x,y)
                loss=abs(c-C)/.02+abs(E-e)/.15+sum(abs(math.log(r[j]/t[j])) for j in (1,2))
                pool.append((loss,t[0],m))
            pool.sort();pool=pool[:5]
            if pool:
                matched.append([v[1] for v in pool]);pairs.append(r[0])
            rows.append([mode,i,k,a,b,'ok',*r,len(pool),st.fmean(v[1] for v in pool) if pool else 'NA',','.join(str(v[2]) for v in pool)])
        # Rotate the evaluable subset together, conditioning on the same flank and coverage criteria.
        if good:
            for sample in rot:
                for attempt in range(100000):
                    shift=g.randrange(n);new=[data((a+shift)%n,(a+shift)%n+b-a) for a,b in good]
                    if all(type(y)==tuple for y in new):break
                else:raise ValueError(k)
                sample.extend(y[0] for y in new)
    for null,obs2,method in [([st.fmean(z) for z in rot],obs,'rotation'),([st.fmean(g.choice(z) for z in matched) for _ in range(2000)],pairs,'matched')]:
        stats.append([mode,method,len(obs2),sum(x>0 for x in obs2),st.fmean(obs2),st.fmean(null),q(null,.025),q(null,.975),(1+sum(v>=st.fmean(obs2) for v in null))/2001])
        print(*stats[-1])
put(d/'skew.tsv','set label id start end status delta left right matched control_mean control_centers',rows)
put(d/'skew_summary.tsv','set null n positive mean null_mean lo hi p',stats)
