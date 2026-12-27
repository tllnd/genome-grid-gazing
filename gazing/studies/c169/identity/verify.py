"""Integrity checks for this frozen C-169 run and its negative results."""
from evidence import local
from common import *
from proteins import translate
assert local('GGCTAA','CTAA')['matches']==4
assert local('AAAA','CCCC')['columns']==0
assert local('ACTGCTAT','ACTGACTAT')['columns']==9
assert translate('ATGAAAGCCTAA')=='MKA*'
assert rc('GAACT')=='AGTTC'
assert (out/'sources.tsv').read_bytes()==Path(__file__).with_name('references.tsv').read_bytes()
assert (out/'clone-sources.tsv').read_bytes()==Path(__file__).with_name('clones.tsv').read_bytes()
g=c169()
def tab(s):return load(out/(s+'.tsv'))
def log_ok(tag,n):
    with (out/(tag+'.log')).open() as f:
        count=0
        for line in f:
            count+=line.startswith('Query:')
            last=line
        assert count==n and last.strip()=='[ok]',(tag,count,last)
log_ok('rfam',4227)
log_ok('pfam',53275)
assert set(dict(fasta(out/'queries.fa')))==set(seeds())
for rank,s in fasta(out/'queries.fa'):
    k,a,b=seeds()[rank]
    assert s==g[k][a:b]
assert len(tab('classifications'))==len(seeds())==48
assert {x['rank'] for x in tab('classifications')}==set(seeds())
assert len(set(x['rank'] for x in tab('peptide-hits')))==10
core=[x for x in tab('clone-comparison') if x['region']=='core']
assert len(core)==8 and max(int(r['matches']) for r in core)==116
for x in core:
    assert x['q_aligned'].replace('-','')==g[x['id']][int(x['start0']):int(x['end0'])]
    assert len(x['q_aligned'])==len(x['t_aligned'])==int(x['columns'])
    assert int(x['matches'])==sum(a==b for a,b in zip(x['q_aligned'],x['t_aligned']))
assert len(tab('family-C169'))==1492 and len(tab('family-GCA_040182555.1'))==961
assert tab('family-counts')[1]['previous64_overlap']=='64'
prev=defaultdict(int)
for line in (out/'sine-like.bed').read_text().splitlines():
    k,a,b,_,_,strand=line.split('\t')
    assert prev[k]<=int(a)<int(b)<=len(g[k])
    prev[k]=int(b)
assert len(prev)==28
assert len(tab('reciprocal'))==8 and sum(int(x['same_gap']) for x in tab('reciprocal'))==3
assert len(tab('introns-924'))==12 and sum(x['intron']!='.' for x in tab('introns-924'))==10
assert len(tab('strain-924'))==5
assert len(tab('intron-controls-924'))==10000 and len(tab('intervention-draws'))==5000
assert len(tab('dfam-index'))==30646
assert len([x for x in tab('domains') if x['rank']=='980' and int(x['overlap_aa'])>=10 and 'ank' in x['domain'].lower()])>0
assert len(tab('rna-controls'))==81 and sum(x['called']=='1' for x in tab('rna-controls'))==80
print('Verified all 48 ranks, clone alignment traces, family counts, controls, profile libraries and figure inputs.')

support={(x['rank'],x['domain'],x['tx']) for x in tab('domains') if int(x['overlap_aa'])>=10}
for rank,domain,proteins in [('926','XRN_N',['g2382.t1','KAK9906344.1','CAL8462583.1']),
                            ('781','OB_NTP_bind',['g247.t1','KAK9907427.1','CAL8463060.1']),
                            ('980','Ank_2',['g2080.t1','KAK9909666.1','CAL8467651.1']),
                            ('417','XRN_M',['KAK9907328.1']),('925','HhH-GPD',['XP_005645166.1'])]:
    assert all((rank,domain,tx) in support for tx in proteins)
assert len({rank for rank,dom,tx in support})==5
for method in ('audio','dna'):
    assert len({r['rank'] for r in tab('blind-overlaps') if r['method'].lower()==method})==64
for tag,n,up,down in [('C169',983,2,125),('GCA_040182555.1',671,5,83)]:
    rows=[r for r in tab('at-triplets') if r['assembly']==tag]
    assert (len(rows),sum(int(r['before'])>=5 for r in rows),sum(int(r['after'])>=5 for r in rows))==(n,up,down)
print('Verified all five domain assignments and the repeat context in both strains.')
