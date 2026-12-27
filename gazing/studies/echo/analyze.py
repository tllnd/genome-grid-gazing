"""Paired comparisons clustered by the contig of each family representative."""
import csv, hashlib, json, math, random, statistics, sys
from collections import defaultdict
from pathlib import Path

out=Path(sys.argv[1])
stage=sys.argv[2]
assert stage in ['dev','test']
def load(name):
    with (out/(name+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(name,keys,rows):
    with (out/(name+'.tsv')).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(keys.split())
        w.writerows(rows)

settings={r['method']:r['group'] for r in load('settings')}
data=load(stage)
assert len(data[0])==len(settings)+6
cases=[r for r in data if r['role']=='case']
assert len(cases)==dict(dev=60,test=49)[stage]
lookup=defaultdict(list)
for row in data:
    if row['role']!='case':
        lookup[row['role'],row['family']].append(row)
def wins(row,role,method):
    x=float(row[method])
    v=[float(r[method]) for r in lookup[role,row['family']]]
    assert len(v)==dict(intron=32,hard=8)[role]
    return sum((x>y)+.5*(x==y) for y in v)/len(v)

def weights(rows):
    rng=random.Random(935771)
    blocks=sorted({r['id'] for r in rows})
    sizes=[sum(r['id']==k for r in rows) for k in blocks]
    draws=[]
    for _ in range(4000):
        w=[0]*len(blocks)
        for _ in blocks:w[rng.randrange(len(blocks))]+=1
        n=sum(a*b for a,b in zip(w,sizes))
        draws.append((w,n))
    return blocks,draws
def interval(rows,values,blocks,draws):
    totals=defaultdict(float)
    for r,x in zip(rows,values):totals[r['id']]+=x
    v=[totals[k] for k in blocks]
    samples=sorted(sum(a*b for a,b in zip(w,v))/n for w,n in draws)
    return samples[99],samples[3899]

result=[]
details=[]
for role in ['intron','hard']:
    eligible=[r for r in cases if lookup[role,r['family']]]
    blocks,draws=weights(eligible)
    base=[wins(r,role,'original') for r in eligible]
    for m,kind in settings.items():
        v=[wins(r,role,m) for r in eligible]
        d=[x-y for x,y in zip(v,base)]
        low,high=interval(eligible,d,blocks,draws)
        rna=[x for x,r in zip(v,eligible) if int(r['targetRNA'])>0]
        result.append([stage,role,m,kind,len(v),len(blocks),statistics.mean(v),v.count(1),statistics.mean(d),
                       low,high,sum(x>0 for x in d),sum(x<0 for x in d),len(rna),statistics.mean(rna)])
        for r,x,b in zip(eligible,v,base):
            details.append([role,m,r['family'],r['label'],r['id'],x,b])
write(stage+'_summary','split panel method group n contigs win first delta low high better worse RNA_n RNA_win',result)
write(stage+'_paired','panel method family label id win original',details)
digest=hashlib.sha256((out/'dev.tsv').read_bytes()).hexdigest()
if stage=='dev':
    def choose(alt):
        pool=[r for r in result if r[1]=='intron' and r[3]!='baseline' and (r[3]=='alternative')==alt]
        return min(pool,key=lambda r:(-r[6],r[2]))[2]
    selected=dict(devSha=digest,echo=choose(False),other=choose(True))
    print(selected)
    (out/'selected.json').write_text(json.dumps(selected,indent=2)+'\n')
    case=next(r for r in cases if r['label']=='69')
    ex=[]
    for m,group in settings.items():
        v=[float(r[m]) for r in lookup['intron',case['family']]]
        ex.append([m,group,case[m],statistics.median(v),1+sum(y>float(case[m]) for y in v),wins(case,'hard',m)])
    write('example','method group score medianControl rank hardWin',ex)
else:
    selected=json.loads((out/'selected.json').read_text())
    assert digest==selected['devSha']
    focus=['dna','dry','original','slope_5','fourth_5','energy_5','identity_22',selected['echo'],selected['other']]
    for r in result:
        if r[2] in focus:print(r[1],r[2],*[round(x,5) for x in r[6:11]])
