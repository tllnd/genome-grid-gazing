"""Summarize target-specific matches and raw DNA read support. Run after search.py."""
from util import *
d=Path(sys.argv[1])
out=d/'checks'
probes=defaultdict(set)
for p in ('probes','extra'):
    for r in read(d/(p+'.tsv')):probes[r['word']].add((r['tag'],int(r['label']),r['kind']))
def load(k):
    res=defaultdict(set)
    for line in (out/(k+'.tsv')).open():
        q,name,_,_,_=line.strip().split('\t')
        res[q].add(name)
    return res
meta=[json.loads(f.read_text()) for f in sorted(out.glob('*.json'))]
assert len(meta)==31
assert all(r['queries']==sha(d/'all.txt') for r in meta)
write(d/'screened.tsv','file bytes sha256 records bases',[[r[k] for k in ('name','size','sha256','records','bases')] for r in meta])
background={m['name'].split('_')[1]:set(load(m['name'])) for m in meta if m['name'].startswith('genome_')}
words=defaultdict(set)
for q,owners in probes.items():
    for t,i,k in owners:
        if k in ('join','shuffle','shift','edge','reverseOrder'):
            if len(owners)>1 or q in background[t]:continue
        words[t,k].add(q)
rna=[r['name'] for r in meta if not r['name'].startswith('genome_') and r['name'][4:] not in ('SRR23937117','SRR36166457','SRR36166453')]
tab=[]
for run in rna:
    obs=load(run)
    for (t,k),qs in sorted(words.items()):
        if k=='tile':continue
        shared=qs.intersection(obs)
        tab.append([run,t,k,len(qs),len(shared),sum(len(obs[q])>=2 for q in shared),len(set().union(*(obs[q] for q in shared)))])
write(d/'rna.tsv','source tag kind probes observed ge2IDs identifiers',tab)
print('RNA results',len(rna),'assemblies and subsets')
for r in tab:
    if r[2] in ('join','edge','reverseOrder','shuffle') and r[4]>0:print('MATCH',r)
# Validate raw hits with a precise substring of at least 90 nt inside one candidate.
# Every qualifying 90-mer contains at least one complete nonoverlapping 30-nt tile.
raw=defaultdict(set);details=[]
for t in 'UHA':
    run=pairs[t]['dna']
    fa={int(k):s.decode() for k,s in records(d/t/'candidates.fa')}
    for line in (out/('raw_'+run+'.tsv')).open():
        q,name,pos,phred,s=line.strip().split('\t')
        for tag,i,k in probes[q]:
            if tag!=t or k!='tile' or name in raw[t,i]:continue
            for v in (s,rev(s)):
                if any(v[j:j+90] in fa[i] for j in range(len(v)-89)):
                    raw[t,i].add(name);details.append((t,i,name));break
write(d/'genomic-evidence.tsv','tag label readID',sorted(details))
stats=[];candidates=[]
for t,r in pairs.items():
    targets=read(d/t/'targets.tsv')
    layout=json.loads((d/t/'layout.json').read_text())
    sm=json.loads((d/t/'summary.json').read_text())
    m=read(d/t/'matches.tsv')
    lists={k:{int(x['label']):int(x['rank']) for x in m if x['method']==k and x['margin']=='128'} for k in ('echo','dna')}
    a,b=(set(lists[k]) for k in ('echo','dna'))
    rec={i for i in range(len(targets)) if raw[t,i]}
    assert (len(a),len(b))==(sm['echo128'][0],sm['dna128'][0])
    stats.append([t,r['taxon'],r['dna'],r['rna'],r['level'],layout['bp'],layout['bp193'],layout['bp256'],len(targets),sm['families'],sm['maxUnits'],sm['long'],sm['ambiguous'],len(a),sm['echo0'][0],len(b),len(a-b),len(b-a),len(rec) if t in 'UHA' else 'NA',len(rec&a) if t in 'UHA' else 'NA'])
    for row in targets:
        i=int(row['label'])
        candidates.append([t,r['dna'],*row.values(),lists['echo'].get(i,''),lists['dna'].get(i,''),len(raw[t,i]) if t in 'UHA' else 'NA'])
write(d/'stage2-results.tsv','tag label DNA RNA scope bases basesInRecords193 basesInRecords256 loci families longest testable ambiguous echo strictEcho dnaGraph onlyEcho onlyDNA rawDNA90 rawEcho90',stats)
write(d/'stage2-candidates.tsv','tag run label id start end strand units first ambiguous exons introns family echoRank dnaRank rawDNA90',candidates)
for row in stats:print(row[0],row[8:])
print('Totals',len(candidates),sum(r[11] for r in stats))
print('RNA raw',sum(r['records'] for r in meta if r['name'] in rna and r['name'].startswith('raw_')))
