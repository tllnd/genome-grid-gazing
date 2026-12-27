"""Combine reference controls, stage 2 and matched plus exploratory RNA checks."""
from util import *
root=Path(sys.argv[1]);data=root/'comparison';old=root/'old'
def save(f,rows):
    with (root/f).open('w',encoding='utf-8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def obs(file):
    by=defaultdict(set);seq=defaultdict(set)
    with file.open() as f:
        for line in f:
            q,name,pos,phred,s=line.strip().split('\t')
            by[q].add(name);seq[q].add(s)
    return by,seq
allpairs={'E':dict(taxon='Epistylis hentscheli',dna='Figshare 64130725',level='reference',rna='SRR38064071'),
          'C':dict(taxon='Campanella sinica',dna='Figshare 64130572',level='reference',rna='SRR38064072'),**pairs}
runsets={t:set([r['rna']]) if r['rna']!='-' else set() for t,r in allpairs.items()}
runsets['E'].add('SRR6486645')
runsets['C'].update('SRR'+str(i) for i in range(38054590,38054605))
for t in 'XY':runsets[t].update(['SRR6486651','SRR6486652','SRR38064070'])
for t in 'NB':runsets[t].update(['SRR6486653','ERR13669952'])
qset=defaultdict(set)
for tag,sources in [('EC',['original-probes']),('UPHANLBV',['probes','extra']),('XY',['xy-probes'])]:
    assigned=defaultdict(set)
    for src in sources:
        for r in read(root/(src+'.tsv')):
            if r['tag'] in tag:assigned[r['word']].add((r['tag'],int(r['label']),r['kind']))
    for t in tag:
        source=data if t in 'ECXY' else root/'checks'
        excluded=set(obs(source/f'genome_{t}.tsv')[0])
        for q,owners in assigned.items():
            if q in excluded or len(owners)>1:continue
            a,i,k=next(iter(owners))
            if a==t and k in ('join','shuffle','shift'):qset[t,i,k].add(q)
meta=sorted([json.loads(f.read_text()) for f in data.glob('*.json') if not f.name.startswith('genome_')],key=lambda r:r['name'])
assert all(m['queries']==sha(root/'combined.txt') for m in meta)
assert sum(m['name'].startswith('contig_') for m in meta)==32
write(root/'RNA-inputs.tsv','name bytes sha256 records bases',[(m['name'],m['size'],m['sha256'],m['records'],m['bases']) for m in meta])
evidence=defaultdict(lambda:defaultdict(set))
read_ids=defaultdict(set)
other=defaultdict(set)
weak=defaultdict(set)
check=[]
for m in meta:
    src=m['name'];mode,run=src.split('_')
    by,seq=obs(data/(src+'.tsv'))
    for (t,i,k),qs in qset.items():
        for q in qs.intersection(by):
            inpanel=run in runsets[t]
            good=(mode=='contig' or len(seq[q])>=2 and len(by[q])>=2)
            check.append((t,i,k,q,run,mode,int(inpanel),len(by[q]),len(seq[q]) if mode=='raw' else 'NA',int(good)))
            if not good and inpanel and k=='join':weak[t,i].add(run)
            if good and inpanel:
                evidence[t,i,k,mode][run].add(q)
                if mode=='raw':read_ids[t,i,k]|={run+'/'+j for j in by[q]}
            elif good and k=='join':other[t,i].add(run)
write(root/'probe-matches.tsv','tag label kind word run type linked identifiers distinctReadSequences passes',sorted(check))
write(root/'eligible-probes.tsv','tag label kind word',[(t,i,k,w) for (t,i,k),qs in sorted(qset.items()) for w in sorted(qs)])
def ranks(t):
    labs=read(old/(t+'.tsv'))
    c=read(old/(t+'-ranking.tsv'))
    for row in labs:row.update(echoRank='',dnaRank='',rawDNA90='NA',gene=row.get('gene',row.get('sameStrandGene')))
    for method,key in [('feedback75_graph22','echoRank'),('dna_graph_22','dnaRank')]:
        for call in c:
            if call['method']!=method:continue
            mid=(int(call['start'])+int(call['end']))//2
            valid=[]
            for i,row in enumerate(labs):
                if row[key] or row['id']!=call['id']:continue
                a,b=int(row['start']),int(row['end'])
                gap=max(0,a-mid,mid-b+1)
                if gap<=128:valid.append((gap,abs(a+b-1-2*mid),i))
            if valid:labs[min(valid)[2]][key]=call['rank']
    return labs
stage=read(root/'stage2-candidates.tsv')
srows={r['tag']:r for r in read(root/'stage2-results.tsv')}
ledger=[];summary=[];contrast=[]
def union(obj):return set().union(*obj.values())
for t,p in allpairs.items():
    loci=ranks(t) if t in 'EC' else [r for r in stage if r['tag']==t]
    records=[]
    rn=runsets[t]
    for i,r in enumerate(loci):
        assert int(r.get('label',i))==i
        ck=evidence[t,i,'join','contig'];rk=evidence[t,i,'join','raw']
        q=qset[t,i,'join'];cont=union(ck);raw=union(rk)
        if not rn:state='DNA only - no matched RNA located'
        elif not q:state='DNA - no eligible join'
        elif t not in 'ECU':state='DNA - genus comparison only' if not (cont or raw) else 'DNA - cross-sample lead'
        elif raw:state='DNA + raw RNA'
        elif cont:state='DNA + assembled RNA'
        elif weak[t,i]:state='DNA - below RNA threshold'
        else:state='DNA - no RNA match'
        quality={'E':'Same species plus independent genus library','C':'Same species','U':'Same name, weak background agreement','H':'18S discordant, genus label uncertain','A':'18S discordant, genus label uncertain'}.get(t,('Genus only' if rn else 'No matched RNA found'))
        a=int(r['start']);b=int(r['end'])
        rec=dict(key=f'{t}-{i:03d}',taxon=p['taxon'],DNA_source=p['dna'],record=r['id'],start0=a,end0=b,start1=a+1,end1=b,strand=r['strand'],units=int(r['units']),family=t+'-'+r['family'],ambiguous=int(r['ambiguous']),echo_rank=r['echoRank'],DNA_graph_rank=r['dnaRank'],raw_DNA_90nt_reads=r['rawDNA90'],same_strand_gene=r.get('gene','NA'),status=state,RNA_comparability=quality,eligible_join_words=len(q),RNA_words=len(cont|raw),assembled_words=len(cont),raw_words=len(raw),raw_read_IDs=len(read_ids[t,i,'join']),RNA_assemblies=' '.join(sorted(ck)),RNA_raw_runs=' '.join(sorted(rk)),subthreshold_runs=' '.join(sorted(weak[t,i])),other_sample_hits=' '.join(sorted(other[t,i])),shuffle_hits=len(union(evidence[t,i,'shuffle','raw'])|union(evidence[t,i,'shuffle','contig'])),proposed_join=''.join(r['exons'].split(',')),gap_sequences=r['exons'],interval_lengths=r['introns'])
        records.append(rec)
    ledger.extend(records)
    count=lambda key:sum(bool(r[key]) for r in records)
    eligible=[r for r in records if r['eligible_join_words']]
    summary.append(dict(tag=t,taxon=p['taxon'],DNA=p['dna'],scope=p['level'],candidates=len(loci),families=len({r['family'] for r in records}),echo100=count('echo_rank'),direct100=count('DNA_graph_rank'),max_units=max((int(r['units']) for r in loci),default=int(srows.get(t,{'longest':0})['longest'])),eligible=len(eligible),RNA_loci=count('RNA_words'),raw_RNA_loci=count('raw_words'),assemblies=count('assembled_words'),below_threshold=sum(r['status']=='DNA - below RNA threshold' for r in records),no_match=sum(r['status']=='DNA - no RNA match' for r in records),genus_only=sum('genus comparison' in r['status'] for r in records),no_RNA_located=sum('no matched RNA' in r['status'] for r in records),no_eligible_join=sum('no eligible join' in r['status'] for r in records),RNA_panel=' '.join(sorted(rn)),raw_DNA_90nt_loci=sum(r['raw_DNA_90nt_reads'] not in ('0','NA') for r in records) if t in 'UHA' else 'NA'))
    for run in sorted(rn|{'ALL'}):
        for mode in ('contig','raw','combined'):
            for k in ('join','shuffle'):
                hit=set();ids=set();fam=set()
                for i,row in enumerate(records):
                    for b in (('contig','raw') if mode=='combined' else [mode]):
                        a=evidence[t,i,k,b]
                        words=union(a) if run=='ALL' else a.get(run,set())
                        if words:hit|=words;ids.add(i);fam.add(row['family'])
                contrast.append((t,run,mode,k,sum(len(qset[t,i,k]) for i in range(len(records))),len(hit),len(ids),len(fam)))
save('ciliate-evidence.csv',ledger);save('ciliate-summary.csv',summary)
write(root/'concordance.tsv','tag run source kind eligible words intervals families',contrast)
print('Status',Counter(r['status'] for r in ledger))
for t in 'EC':
    print(t,[(x[1],x[2],*x[5:]) for x in contrast if x[0]==t and x[3]=='join' and x[1] in ['ALL','SRR38064071','SRR6486645','SRR38064072']])
    a=[r for r in ledger if r['key'][0]==t]
    print('echo hits w RNA',sum(bool(r['RNA_words']) and bool(r['echo_rank']) for r in a),'outside genes',[(r['key'],r['raw_words'],r['assembled_words']) for r in a if r['same_strand_gene']=='0' and r['RNA_words']])
print('Other matches',Counter((r[0],r[4]) for r in check if r[0] not in 'EC' and r[2]=='join' and r[-1]))
print('Raw reads',sum(r['records'] for r in meta if r['name'].startswith('raw_')))
