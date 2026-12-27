"""Add annotation, bridging and per-base quality checks. Works offline on the archived match tables."""
from util import *
d=Path(sys.argv[1])
def read_csv(file):
    with file.open() as f:return list(csv.DictReader(f))
rows=read_csv(d/'ciliate-evidence.csv')
ann={r['key']:r for r in read(d/'epistylis-outside.tsv')}
bridges=read(d/'bridges.tsv')
samples={r['tag']:r for r in read_csv(d/'ciliate-summary.csv')}
by=defaultdict(list)
for b in bridges:by[b['key']].append(b)
assert len(ann)==6 and set(by)<=set(ann)
for r in rows:
    key=r['key'];a=ann.get(key,{})
    r['RNA_panel']=samples[key[0]]['RNA_panel']
    for name,field in [('nearest_same_gene','gene'),('gene_start1','geneStart1'),('gene_end1','geneEnd1'),('distance_bp','gapToGene'),('opposite_gene_overlap','oppositeOverlap'),('unique_flanks','uniqueFlanks')]:
        r[name]=a.get(field,'')
    r['bridge_read_ids']=' '.join(x['id'] for x in by[key] if x['type']=='raw')
    r['bridge_distinct_sequences']=len({x['sequence_sha256'] for x in by[key] if x['type']=='raw'}) if a else ''
    r['bridge_gap_nt']=' '.join(sorted(set(x['gap'] for x in by[key])))
    r['bridge_resumes_at1']=' '.join(sorted(set(x['first_base_1based'] for x in by[key])))
    r['note']={'E-135':'Two reads span the 50-nt join. Three other reads extend into the nearby 5-prime UTR. Exploratory transcript extension.','E-071':'Six read IDs (five sequences) anchor the downstream flank. Large family.','E-074':'Opposite-strand gene overlap. One raw read plus a contig bridge.'}.get(key,'')
q={}
for r in read(d/'eligible-probes.tsv'):
    if r['kind']!='join':continue
    assert r['word'] not in q
    q[r['word']]=r['tag']+'-'+r['label'].zfill(3)
results=[]
for run in ('SRR38064071','SRR6486645'):
    counts=defaultdict(lambda:defaultdict(set))
    with (d/'comparison'/('raw_'+run+'.tsv')).open() as f:
        for line in f:
            word,name,pos,phred,seq=line.strip().split('\t')
            if not q.get(word,'').startswith('E-'):continue
            assert canon(seq[int(pos):int(pos)+30])==word
            for cutoff in (0,10,20,30):
                if int(phred)>=cutoff:counts[cutoff,word][name].add(seq)
    for c in (0,10,20,30):
        selected={w for (k,w),v in counts.items() if k==c and len(v)>=2 and len(set().union(*v.values()))>=2}
        results.append((run,c,len(selected),len({q[w] for w in selected})))
write(d/'quality.tsv','run minPhred words intervals',results)
print(results)
assert len(rows)==1453 and len(samples)==18
assert sum(int(r['eligible_join_words'])>0 for r in rows if r['key'][0] not in 'EC')==190
assert len({r['key'] for r in rows})==len(rows)
assert all(r['proposed_join']==r['gap_sequences'].replace(',','') and int(r['end1'])-int(r['start1'])+1==sum(map(int,r['interval_lengths'].split(',')))+len(r['proposed_join']) for r in rows)
assert all(r['RNA_words']=='0' and not r['other_sample_hits'] for r in rows if r['key'][0] not in 'EC')

# Explore exact full-length joins separately from the per-run two-read rule.
lookup={r['key']:r for r in rows}
full=defaultdict(dict)
for file in sorted((d/'comparison').glob('raw_*.tsv')):
    run=file.stem[4:]
    with file.open() as f:
        for line in f:
            word,name,_,_,seq=line.strip().split('\t')
            if word not in q:continue
            k=q[word];r=lookup[k];j=r['proposed_join']
            if run not in r['RNA_panel'].split() or len(j)>len(seq):continue
            if j in seq or rev(j) in seq:full[k][name]=seq
for r in rows:
    reads=full[r['key']]
    r['full_join_read_IDs']=len(reads)
    r['full_join_distinct_sequences']=len(set(reads.values()))
    r['full_join_runs']=' '.join(sorted({name.split('.')[0] for name in reads}))
    r['full_join_examples']=' '.join(sorted(reads)[:5])
print('At least one full join in raw RNA',Counter(k[0] for k,v in full.items() if v))
print('Both E libraries', [r['key'] for r in rows if r['key'][0]=='E' and ' ' in r['full_join_runs']])
assert set(full['E-135'])=={'SRR38064071.100369','SRR6486645.377980'}
with (d/'ciliate-evidence.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader();w.writerows(rows)
