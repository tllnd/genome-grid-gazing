"""Numerical and coordinate checks and post hoc intron-spacing analysis."""
import csv,statistics as st,collections,sys,math
from pathlib import Path
out=Path(sys.argv[1]); here=Path(__file__).resolve().parent
def load(name,base=out):
    with open(base/(name+'.tsv')) as f:return list(csv.DictReader(f,delimiter='\t'))
s=load('lag_scores')
def vals(group,method,k):
    return {int(x['lag']):float(x[k]) for x in s if x['split']==group and x['method']==method and x['controls']=='intron'}
target={};windows=0
with open(out/'windows.tsv') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        windows+=1
        if r['role']=='case':target[r['family']]=r
assert windows==4461 and len(target)==109
counts=collections.defaultdict(collections.Counter)
for r in load('spacing',here):counts[r['family']][int(r['startGap'])]=int(r['count'])
assert set(counts)==set(target)
rows=[]
for group in ('test','dev'):
    scores=vals(group,'echo','win')
    assert len(scores)==53
    top=max(scores,key=scores.get)
    primary=next(r for r in load('contrasts') if (r['split'],r['controls'],r['method'],r['statistic'],r['pitch'],r['contrast'])==(group,'intron','echo','win','10','paired'))
    assert abs(st.mean(scores[i]-scores[i-5] for i in range(10,51,10))-float(primary['delta']))<1e-12
    k=[key for key,row in target.items() if row['split']==group]
    n=len(k);assert n==dict(test=49,dev=60)[group]
    contrast=[(counts[i][43]-counts[i][44])/sum(counts[i].values()) for i in k]
    dna=[float(target[i]['identity_43'])-float(target[i]['identity_44']) for i in k]
    votes=[a*b for a,b in zip(contrast,dna) if a*b!=0]
    gaps=sum((counts[i] for i in k),collections.Counter())
    noise=[float(r['band22']) for r in load('noise')[1:]]
    curve=vals(group,'echo','control_mean')
    rows.append([group,n,top,scores[top],gaps[43],sum(gaps.values()),sum(x>0 for x in votes),len(votes),
                 st.correlation(contrast,dna),st.correlation(noise,list(curve.values()))])
    assert abs(vals(group,'identity','difference')[43]-
               st.mean(float(target[i]['identity_43']) for i in k)+vals(group,'identity','control_mean')[43])<1e-11
with (out/'diagnostics.tsv').open('w') as f:
    t=csv.writer(f,delimiter='\t',lineterminator='\n')
    t.writerow('split families best_lag win starts43 total_starts concordant untied r_spacing_identity r_control_noise'.split());t.writerows(rows)
print('PASS. Window counts, ranking arithmetic, sequence identity and spacing coverage.')
