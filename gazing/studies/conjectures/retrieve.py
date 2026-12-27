"""Join fixed rankings to independently derived labels and evaluate restricted rotations."""
from common import *
summary=[];all_matches=[];primary=[]
for r in tab(root/'P/tests.tsv'):
    if r['record']=='NC_022111.1' and r['mask']=='all':primary.append([r['branch'],'P',float(r['p'])])
for tag in 'SE':
    d=root/tag
    sizes={r['id']:int(r['length']) for r in tab(d/'records.tsv')}
    meta=json.load(open(d/'layout.json')); assert meta['ng']==meta['nb']==sum(sizes.values())
    mb=meta['nb']/1e6
    labels=tab(d/'labels.tsv');target=collections.defaultdict(list)
    families=[r.get('family',i) for i,r in enumerate(labels)]
    for i,r in enumerate(labels):target[r['id']].append((int(r['start']),int(r['end']),i))
    gen=rng('rotate'+tag);shifts={}
    for k,items in target.items():
        n=sizes[k];v=[0]
        while len(v)<2001:
            x=gen.randrange(n)
            if all((a+x)%n+b-a<=n for a,b,i in items):v.append(x)
        shifts[k]=v
    lists=collections.defaultdict(list)
    for r in tab(d/'rank.tsv'):lists[r['method']].append(r)
    null=[];recovered={}
    for method,rank in lists.items():
        # Prepare eligible matches. Choose nearest interval, then nearest midpoint, once per label.
        options=[]
        for row in rank:
            x=int(row['center']);k=row['id'];n=sizes[k];opt=[]
            if k in target:
                for shift in shifts[k]:
                    choices=[]
                    for a,b,i in target[k]:
                        u=(a+shift)%n;v=u+b-a
                        dist=max(0,u-x,x-v+1)
                        if dist<=128:choices.append((dist,abs(u+v-1-2*x),i))
                    opt.append(sorted(choices))
            options.append(opt)
        def match(B,j,pad=128):
            found={}
            for pos,opt in enumerate(options[:B]):
                if opt:
                    for dist,mid,i in opt[j]:
                        if dist<=pad and i not in found:
                            found[i]=pos;break
            return found
        for density in [1,5,10]:
            B=min(100,math.ceil(density*mb));assert len(rank)>=B
            obs=match(B,0);strict=match(B,0,0);vals=[len(match(B,i)) for i in range(1,2001)]
            p=(1+sum(x>=len(obs) for x in vals))/2001
            branch=method.split('_')[0]
            broad=recovered.get((branch,density),{})
            if method.endswith('_peak'):
                if density==5:primary.append([branch,tag,p])
                recovered[branch,density]=obs
            f=len({families[i] for i in obs})
            summary.append([tag,method,density,B,len(labels),len(obs),len(strict),f,len(set(families)),len(set(obs)-set(broad)) if method.endswith(('_wide','_short')) else '-',sum(int(labels[i]['units'])>=4 for i in obs) if tag=='S' else '-',(B-len(obs))/mb,sum(int(r['end'])-int(r['start']) for r in rank[:B]),256*B,st.fmean(vals),q(vals,.5),q(vals,.95),p])
            if density==5:
                null.append((method,vals))
                print(tag,method,len(obs),len(strict),f,st.fmean(vals),q(vals,.95),p)
                for i,pos in obs.items():
                    all_matches.append([tag,method,pos+1,i,families[i],rank[pos]['id'],rank[pos]['center'],labels[i]['start'],labels[i]['end'],labels[i]['units']])
    put(d/'rotations.tsv',' '.join(m for m,_ in null),zip(*(v for _,v in null)))
put(root/'retrieval.tsv','ref method perMb budget loci hits strict families total_families additional long4 unmatched_perMb bp footprint256 null_mean null_median null_p95 p',summary)
put(root/'matches.tsv','ref method rank label family id center start end units',all_matches)
adj=[]
for method in ['dna','audio']:
    prev=0
    for i,(br,tag,p) in enumerate(sorted([t for t in primary if t[0]==method],key=lambda r:r[2])):
        prev=max(prev,min(1,(3-i)*p));adj.append((br,tag,p,prev))
put(root/'primary.tsv','branch ref p Holm',adj)
