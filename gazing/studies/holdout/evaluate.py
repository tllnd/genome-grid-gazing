"""Evaluate locked lists. All coordinates are zero-based, half-open."""
from screen import files, here, rows, read
from pathlib import Path
from collections import Counter,defaultdict
import os, sys, subprocess, re, json, statistics as st
root,tag=Path(sys.argv[1]).resolve(),sys.argv[2]
out=root/tag
os.environ.update(ROOT=str(out),INPUT=str(root/'input'))
sys.path.insert(0,str(here.parent/'conjectures'))
from labels import arrays, rc, rng, put
seqs,ann,stats=files(root,tag)
def path(name):return root/(tag+'-'+name+'.tsv')
calls=defaultdict(list)
for r in rows(out/'ranks.tsv'):
    calls[r['method']].append((r['id'],int(r['start']),int(r['end']),float(r['score']),float(r['tail'])))
    assert len(calls[r['method']])==int(r['rank'])
assert len(calls)==8 and all(len(v)==100 for v in calls.values())
lead='feedback75_graph22'
genes=defaultdict(list)
tx=defaultdict(set)
apc=[]
with read(ann) as f:
    for line in f:
        if line.startswith('#') or not line.strip():continue
        k,_,feat,a,b,_,d,_,info=line.rstrip().split('\t',8)
        if k not in seqs or feat not in ['gene','exon']:continue
        a,b=int(a)-1,int(b)
        assert 0<=a<b<=len(seqs[k])
        if feat=='gene':
            genes[k,d].append((a,b))
            continue
        ids=re.search('transcript_id "([^"]+)"' if tag=='F' else r'(?:^|;)Parent=([^;]+)',info)
        assert ids,info
        for name in ids[1].split(','):
            tx[k,d,name].add((a,b))
            if tag=='A' and 'AT3G05870' in info:apc.append((k,a,b,d,name,b-a))
assert tx
if tag=='A':
    assert apc
    put(out/'APC11.tsv','id start end strand transcript nt',sorted(apc))
stats['transcripts']=len(tx)
short=set()
internal=set()
runs={2:[],15:[]}
for (k,d,name),ex in tx.items():
    xs=sorted(ex)[1:-1]
    if tag=='F':genes[k,d].append((min(ex)[0],max(y for x,y in ex)))
    for a,b in xs:
        if b-a<=15:short.add((k,a,b,d))
        internal.add((k,a,b,d))
    for n in runs:
        t=mx=0
        for a,b in xs:
            t=(t+1) if b-a<=n else 0
            mx=max(mx,t)
        runs[n].append(mx)
stats['internal']=len(internal)
stats['internal_histogram_nt']=dict(sorted(Counter(b-a for k,a,b,d in short).items()))
for n in runs:
    stats['short'+str(n)]={'distinct':sum(b-a<=n for k,a,b,d in short),
                           'transcripts':sum(x>0 for x in runs[n]),'longest':max(runs[n])}
put(out/'short.tsv','id start end strand nt',[(k,a,b,d,b-a) for k,a,b,d in sorted(short)])
print(tag,'short',stats['short2'],stats['short15'],flush=True)
raw=[(r['id'],int(r['start']),int(r['end']),r['strand'],int(r['units']),int(r['first'])) for r in rows(path('paths'))]
stats['raw_paths']=len(raw)
stats['max_units']=max(int(r['maxUnits']) for r in rows(path('spans')))
occupied=defaultdict(list)
kept=[]
for r in sorted(raw,key=lambda r:-r[4]):
    k,a,b=r[:3]
    if any(a<y and x<b for x,y in occupied[k]):continue
    occupied[k].append((a,b))
    kept.append(r)
kept.sort()
fasta=out/'structural.fa'
fasta.write_text(''.join(f'>{i}\n{seqs[k][a:b]}\n' for i,(k,a,b,*_) in enumerate(kept)))
parent=list(range(len(kept)))
def family(i):
    while i!=parent[i]:i=parent[i]
    return i
with (out/'families.paf').open('w') as f:
    if kept:subprocess.run(['minimap2','-t','1','-x','ava-ont','-k','11','-w','5','-m','35','-c',fasta,fasta],stdout=f,check=True)
for line in (out/'families.paf').read_text().splitlines():
    t=line.split('\t')
    if int(t[9])>=.8*int(t[10]) and min(int(t[3])-int(t[2]),int(t[8])-int(t[7]))>=.8*min(int(t[1]),int(t[6])):
        u,v=sorted([family(int(t[0])),family(int(t[5]))])
        parent[v]=u
fams=[family(i) for i in range(len(kept))]
target=defaultdict(list)
labels=[]
for i,(k,a,b,d,n,e) in enumerate(kept):
    target[k].append((a,b,i))
    x=seqs[k][a:b]
    oriented=x if d=='+' else rc(x)
    # Include downstream bases for the terminal acceptor tie flag.
    after=seqs[k][b:b+10] if d=='+' else rc(seqs[k][max(0,a-10):a])
    left,right,units,first,amb,exons,sites=next(arrays(oriented+after))
    assert (left,right,units,first)==(0,len(x),n,e)
    overlaps=int(any(a<y and p<b for p,y in genes[k,d]))
    gaps=[(y,j) for (_,y),(j,_) in zip(sites,sites[1:])]
    exact=sum((k,a+x,a+y,d) in internal if d=='+' else (k,b-y,b-x,d) in internal for x,y in gaps)
    labels.append((i,k,a,b,d,n,e,fams[i],overlaps,amb,exact,','.join(exons),','.join(str(y-x) for x,y in sites)))
put(out/'targets.tsv','label id start end strand units first family sameStrandGene ambiguous exactGaps exons introns',labels)
stats.update(loci=len(labels),families=len(set(fams)),same_strand_gene=sum(r[8] for r in labels),
             ambiguous=sum(r[9] for r in labels),annotated_gaps=sum(r[10] for r in labels),
             largest_family=max(Counter(fams).values(),default=0))
print(tag,'labels',len(labels),len(set(fams)),flush=True)
targets=[(k,a,b,i) for i,(k,a,b,*_) in enumerate(kept)]
if apc:
    targets.append((apc[0][0],min(r[1] for r in apc),max(r[2] for r in apc),'APC11'))
    stats['apc11_min_annotated_exon']=min(r[-1] for r in apc)
    stats['apc11_calls_overlapping_gene']=sum(k==targets[-1][0] and a<targets[-1][2] and b>targets[-1][1] for k,a,b,*_ in calls[lead])
put(path('targets'),'id start end label',targets)
subprocess.run([root/'rank',root,tag,'100'],check=True)
alt=rows(path('calls'))
assert len(alt)==100
stats['cpp_agreement']=sum((k,x,y-x)==(r['id'],int(r['start']),int(r['width'])) and abs(s-float(r['score']))<1e-7 and abs(p-float(r['tail']))<1e-10
                           for (k,x,y,s,p),r in zip(calls[lead],alt))
print('cpp',stats['cpp_agreement'],flush=True)
diagnostic=[]
for rank,(k,x,y,*_) in enumerate(calls[lead],1):
    seq=seqs[k][x:y]
    prop=[sum(a==b for a,b in zip(seq,seq[j:]))/(len(seq)-j) for j in range(1,101)]
    diagnostic.append((rank,k,x,y,prop.index(max(prop))+1,max(prop),prop[21],int(any(h==k and x<b and y>a for h,a,b,_ in short))))
put(out/'diagnostic.tsv','rank id start end bestLag identity lag22 overlapsShort',diagnostic)
stats['calls_identity90']=sum(r[5]>=.9 for r in diagnostic)
stats['calls_identity90lag22']=sum(r[6]>=.9 for r in diagnostic)
stats['median_best_identity']=st.median(r[5] for r in diagnostic)
stats['overlap_short']=sum(r[-1] for r in diagnostic)
(out/'stats.json').write_text(json.dumps(stats,indent=2)+'\n')
assert stats['cpp_agreement']==100
if not kept:sys.exit(0)
gen=rng('rotate'+tag)
shifts={}
for k,items in target.items():
    n=len(seqs[k])
    v=[0]
    while len(v)<2001:
        h=gen.randrange(n)
        if all((x+h)%n+y-x<=n for x,y,i in items):v.append(h)
    shifts[k]=v
summary=[];matches=[];rotations=[];membership={}
for method,ranked in calls.items():
    relevant=[(j+1,k,(a+b)//2) for j,(k,a,b,*_) in enumerate(ranked) if k in target]
    def match(trial,margin=128):
        found={}
        for rank,k,z in relevant:
            h=shifts[k][trial];size=len(seqs[k])
            choices=[]
            for x,y,i in target[k]:
                if i in found:continue
                a=(x+h)%size
                b=a+y-x
                dist=max(0,a-z,z-b+1)
                if dist<=margin:choices.append((dist,abs(a+b-1-2*z),i))
            if choices:
                dist,_,i=min(choices)
                found[i]=(rank,dist)
        return found
    observed=match(0)
    strict=match(0,0)
    membership[method]={fams[i] for i in observed}
    for pad,hits in [(128,observed),(0,strict)]:
        for i,(rank,gap) in hits.items():matches.append((method,pad,rank,i,fams[i],gap))
    null=[]
    for j in range(1,2001):
        v=match(j)
        null.append((len(v),len({fams[i] for i in v})))
        rotations.append((method,j,*null[-1]))
    for budget in (25,50,100):
        h=[i for i,(r,_) in observed.items() if r<=budget]
        q=[i for i,(r,_) in strict.items() if r<=budget]
        f=Counter(fams[i] for i in h)
        more=[]
        for col,obs in enumerate([len(h),len(f)]):
            vals=[r[col] for r in null]
            more.extend([st.fmean(vals),(1+sum(x>=obs for x in vals))/2001] if budget==100 else ['NA','NA'])
        summary.append((method,budget,len(h),len(f),len(q),len({fams[i] for i in q}),max(f.values(),default=0),
                        sum(labels[i][8] for i in h),sum(labels[i][9] for i in h),*more))
    print(summary[-1],flush=True)
put(out/'summary.tsv','method budget hits families strict strictFamilies largest sameGene ambiguous nullHits pHits nullFamilies pFamilies',summary)
put(out/'matches.tsv','method pad rank label family gap',matches)
put(out/'rotations.tsv','method trial hits families',rotations)
put(out/'membership.tsv','family loci '+' '.join(calls),[(f,fams.count(f),*(int(f in membership[m]) for m in calls)) for f in sorted(set(fams))])
