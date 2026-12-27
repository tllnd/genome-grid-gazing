from common import *
d=root/'H'
assert hashlib.sha256((d/'scores.tsv').read_bytes()).hexdigest()==(d/'blind.sha256').read_text().split()[0]
key={r['id']:r for r in tab(d/'key.tsv')}
panel={r['id']:r for r in tab(d/'panel.tsv')}
data=[{**r,**key[r['id']]} for r in tab(d/'scores.tsv')]
out=[]
for task in ('25','220','281'):
    for br in ('dna','audio'):
        s=[r for r in data if r['task']==task and r['branch']==br]
        case,=[r for r in s if r['case']=='1']
        controls=[r for r in s if r['case']=='0']
        assert len(controls)==199
        def rank(r,k):return 1+sum(float(z[k])>float(r[k]) for z in controls)
        def med(k):return st.median(float(z[k]) for z in controls)
        out.append([task,br,case['score'],rank(case,'score'),med('score'),case['before'],case['after'],rank(case,'P3'),case['gc'],med('gc'),len(panel[case['id']]['query']),st.median(len(panel[r['id']]['query']) for r in controls),len(set(r['family'] for r in controls))])
        print(*out[-1])
put(d/'result.tsv','task branch score rank median before after P3rank gc median_gc length median_length groups',out)
