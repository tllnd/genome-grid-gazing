"""Rank each target only against its matched controls. Families have equal weight."""
from pathlib import Path
import sys,random,csv,math,statistics,collections
from functools import lru_cache
out=Path(sys.argv[1])
def write(name,head,rows):
    with open(out/(name+'.tsv'),'w') as f:
        t=csv.writer(f,delimiter='\t',lineterminator='\n')
        t.writerow(head.split());t.writerows(rows)
def avg(v):return sum(v)/len(v)
cases={}
groups=collections.defaultdict(list)
with (out/'windows.tsv').open() as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row['role']=='case':cases[row['family']]=row
        else:groups[row['family'],row['role']].append(row)
assert len(cases)==109
methods='original currentOnly graph22 echo negative isolated fixedGraph movingGraph dnaGraph identity excess'.split()
baseline={'original','currentOnly','graph22'}
def field(m,d):return m if m in baseline else m+'_'+str(d)
def at(seq,position):
    a=math.floor(position);t=position-a
    return seq[a] if not t else (1-t)*seq[a]+t*seq[a+1]

@lru_cache(None)
def resampling(contigs):
    rng=random.Random(84931)
    blocks=sorted(set(contigs))
    index=[blocks.index(k) for k in contigs]
    sizes=[index.count(i) for i in range(len(blocks))]
    draws=[]
    for _ in range(4000):
        w=[0]*len(blocks)
        for _ in blocks:w[rng.randrange(len(blocks))]+=1
        draws.append((w,sum(a*b for a,b in zip(w,sizes))))
    return index,draws
def ci(contigs,v):
    ix,draws=resampling(contigs)
    sums=[0]*len(draws[0][0])
    for i,z in zip(ix,v):sums[i]+=z
    b=sorted(sum(a*x for a,x in zip(w,sums))/n for w,n in draws)
    return b[99],b[3899]
def compare(y,step,offset):
    full=[at(y,i*step) for i in range(1,6)]
    half=[at(y,(i-.5)*step) for i in range(1,6)]
    if offset:
        full=full[:4]
        half=[(x+z)/2 for x,z in zip(half,half[1:])]
    return avg(full),avg(half)
measures=[];effects=[];pairwise=[];example=[]
for subset in ['test','dev','all']:
    for role in ['intron','hard']:
        which=[k for k,x in cases.items() if (subset=='all' or x['split']==subset) and groups[k,role]]
        n=len(which);contigs=tuple(cases[k]['id'] for k in which)
        assert all(len(groups[k,role])==(32 if role=='intron' else 8) for k in which)
        for m in methods:
            start=2 if m in ('movingGraph','dnaGraph') else 1
            stats=[{} for _ in which];diffs=[{} for _ in which]
            for d in ([0] if m in baseline else range(start,54)):
                key=field(m,d)
                scores=[];xs=[];ys=[]
                for i,k in enumerate(which):
                    x=float(cases[k][key]);v=[float(r[key]) for r in groups[k,role]]
                    w=avg([(x>y)+.5*(x==y) for y in v])
                    stats[i][d]=w;diffs[i][d]=x-avg(v)
                    scores.append(w);xs.append(x);ys.append(avg(v))
                    if subset=='dev' and cases[k]['label']=='69':
                        example.append([role,m,d,x,statistics.median(v),w,1+sum(y>x for y in v)])
                measures.append([subset,role,m,d,n,avg(scores),sum(x==1 for x in scores),avg(xs),avg(ys),avg(xs)-avg(ys)])
            if m in baseline:continue
            for pitch in [10,10.5]:
                for mode in ['paired','bracketed']:
                    for what,curves in [('win',stats),('raw_difference',diffs)]:
                        if what=='raw_difference' and m not in ['identity','echo']:continue
                        vals=[compare(y,pitch,mode=='bracketed') for y in curves]
                        f=[x for x,y in vals];h=[y for x,y in vals]
                        delta=[x-y for x,y in vals]
                        low,high=ci(contigs,delta) if subset=='test' else ('','')
                        effects.append([subset,role,m,what,pitch,mode,n,avg(f),avg(h),avg(delta),low,high,
                                        sum(x>1e-12 for x in delta),sum(x< -1e-12 for x in delta)])
                        if mode=='paired' and what=='win':
                            for i in range(1,6):
                                a=pitch*(i-.5);b=pitch*i
                                u=avg([at(y,a) for y in curves]);v=avg([at(y,b) for y in curves])
                                pairwise.append([subset,role,m,pitch,i,a,b,u,v,v-u])
write('lag_scores','split controls method lag n win first target_mean control_mean difference',measures)
write('contrasts','split controls method statistic pitch contrast n full half delta low high positive negative',effects)
write('pairs','split controls method pitch turn half_gap full_gap half_win full_win delta',pairwise)
write('example_69','controls method lag target median_control win rank',example)
print('Contrasts are full minus half, in percentage points')
for r in effects:
    if r[0]=='test' and r[2]=='echo' and r[3]=='win':
        print(*r[1:7],*[round(v*100,3) for v in r[7:12]])
