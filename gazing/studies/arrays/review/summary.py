"""Rebuild the candidate-level CSV and review from the captured tables, in the project root."""
from evidence import *
from statistics import median

def read(key):
    return rows(out/(key+".tsv"))
def byid(data):
    return {x["label"]:x for x in data}
scores=read("scores")
S=byid(r for r in scores if r["role"]=="human")
A=byid(read("annotations"))
J=byid(read("structure"))
near=byid(r for r in rows(base/"hg38-near.tsv") if r["width"]=="256")
matched=byid(rows(base/"hg38-matched.tsv"))
probes=read("probes")
hits={k:{x["word"]:x for x in read(k+"-hits")} for k in ["genome","mrna","refMrna"]}
def found(w,k):
    return int(hits[k][w]["hits"])>0
def mRNA(w):
    return found(w,"mrna") or found(w,"refMrna")
def words(k,lab=None):
    kinds={"left","right"} if k=="edges" else {k}
    return {x["word"] for x in probes if (lab is None or lab==x["label"]) and x["kind"] in kinds}
def count(ws):
    return sum(mRNA(w) for w in ws)
def specific(ws):
    return sum(mRNA(w) and not found(w,"genome") for w in ws)
def coord(r):
    return f"{r['id']}:{int(r['start'])+1:,}–{int(r['end']):,} ({r['strand']})"
def fmt(x):
    return f"{float(x):.3f}"
def gene(a):
    if a['v50Same']!='-':return a['v50Same'].replace(',',', ')
    return 'opposite '+a['v50Opp'] if a['v50Opp']!='-' else '—'
def med(items,k):
    return median(float(r[k]) for r in items)
def group(i):
    for v in [(3,4),(11,19,20),(16,23),(18,21)]:
        if i in v:return '+'.join(map(str,v))
    return str(i)
data=[];table=[]
assert len(H)==len(A)==len(S)==len(J)==25
for i,h in enumerate(H,1):
    lab=h['label'];assert lab=='chain'+str(i)
    a,j,s,m=A[lab],J[lab],S[lab],matched.get(lab,{})
    assert abs(float(s['padded'])-float(near[lab]['score']))<1e-7
    assert all(int(a[t+v])==0 for t in ['v49','v50','RefSeq'] for v in ['Tiny','Short'])
    c=[x for x in scores if x['role']=='control' and x['label']==lab]
    beaten=sum(float(x['inside'])<float(s['inside']) for x in c)
    edges,intern,ordinary=[words(k,lab) for k in ('edges','internal','ordinary')]
    d=dict(candidate=i,region_group=group(i),hg38_chr=h['id'],start_1based=int(h['start'])+1,end_inclusive=h['end'],motif_strand=h['strand'],
       GENCODE50_same=a['v50Same'],GENCODE50_opposite=a['v50Opp'],GENCODE50_containing_intron_transcripts=a['v50Single'],
       GENCODE50_exon_overlap_transcripts=a['v50Exonic'],RefSeq_same=a['RefSeqSame'],RefSeq_opposite=a['RefSeqOpp'],
       predicted_introns=j['units'],internal_exons=int(j['units'])-1,joined_nt=j['joinedLength'],in_20_to_22=j['in20to22'],
       percent_20_to_22=round(float(s['pct20to22']),2),longest_run_20_to_22=j['run20to22'],longest_run_any_parse_in_interval=j['longestAny20to22'],
       parses_fixed_ends_count_and_first_gap=j['fixedEndPaths'],complete_1plus2_codons=j['codons'],distinct_codons=j['distinctCodons'],
       stops=j['standardStops'],nonterminal_stops=j['nonterminalStops'],TRF_coverage_pct=a['simpleRepeatPct'],TRF_control_period_bp=s['period'],
       TRF_all_periods_bp=a['TRFperiods'],segmental_duplication_pct=a['genomicSuperDupsPct'],best_lag_bp=h['topLag1to100'],best_lag_identity_fraction=h['identityAtTop'],
       graph_midpoint=s['midScore'],graph_peak_center_inside=s['inside'],graph_peak_with_128bp_margin=s['padded'],
       prior_rank_within_6517=m.get('rank',''),prior_center_distance_bp=m.get('distance',''),
       matched_repeats_lower_peak=beaten,matched_repeats_total=len(c),matched_repeats_median_peak=med(c,'inside'),
       boundary_words=len(edges),boundary_mRNA=count(edges),internal_words=len(intern),internal_mRNA=count(intern),
       internal_mRNA_absent_from_genome=specific(intern),ordinary_junction_words=len(ordinary),ordinary_mRNA_absent_from_genome=specific(ordinary),
       ordinary_example_RefSeq=uniq(hits['refMrna'][w]['first'] for w in ordinary if found(w,'refMrna') and not found(w,'genome')))
    data.append(d)
    table.append(f"| {i} | {coord(h)} | {gene(a)} | {j['in20to22']}/{j['units']} | {j['run20to22']} | {s['period']} | {fmt(s['midScore'])} | {fmt(s['inside'])} | {beaten}/{len(c)} | {specific(ordinary) if ordinary else '—'} |")
assert len(set(r['region_group'] for r in data))==20
assert sum(float(r['simpleRepeatPct'])==100 for r in A.values())==18
assert sum(r['ordinary_mRNA_absent_from_genome']>0 for r in data)==13
assert sum(r['distinct_codons'] in ('1','2') for r in data)==24
assert [r['candidate'] for r in data if int(r['nonterminal_stops'])]==[6,13]
assert [r['candidate'] for r in data if int(r['longest_run_any_parse_in_interval'])>=10]==[14]
assert [r['candidate'] for r in data if int(r['in_20_to_22'])==0]==[11,12,19,22]
assert median(r['matched_repeats_lower_peak']/r['matched_repeats_total'] for r in data)==.50
for k,test in [('edges',(48,0,0)),('internal',(71,8,0)),('ordinary',(43,16,16))]:
    ws=words(k)
    assert (len(ws),count(ws),specific(ws))==test
with (out/'human-array-evidence.csv').open('w') as f:
    w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
    w.writeheader();w.writerows(data)
E=[s for s in scores if s['role']=='ciliate']
comp=[]
for tag,subset in [('Human DNA candidates',list(S.values())),('Epistylis DNA candidates',E),('Epistylis subset with assembled RNA matches',[s for s in E if int(s['RNA'])>0])]:
    comp.append(f"| {tag} | {len(subset)} | {med(subset,'n'):g} | {med(subset,'pct20to22'):.1f}% | {med(subset,'midScore'):.3f} | {med(subset,'inside'):.3f} |")
template=Path(__file__).with_name('review-template.md').read_text()
(out/'human-array-review.md').write_text(template.replace('{comparison}', '\n'.join(comp)).replace('{table}', '\n'.join(table)))
print('Checked 25 intervals and 3 mRNA comparisons.')
print(*comp,sep='\n')
