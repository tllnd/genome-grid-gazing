from family import *
from statistics import median

def local(x,y):
    """Smith-Waterman with linear gap cost. Return a trace, without terminal gaps."""
    d=[[0]*(len(y)+1) for _ in range(len(x)+1)]
    best=i1=j1=0
    for i,a in enumerate(x,1):
        prev=d[i-1]
        row=d[i]
        for j,b in enumerate(y,1):
            cell=max(0,prev[j-1]+(2 if a==b else -3),prev[j]-4,row[j-1]-4)
            row[j]=cell
            if cell>best:best,i1,j1=cell,i,j
    i,j=i1,j1
    u=[];v=[]
    while d[i][j]:
        if d[i][j]==d[i-1][j-1]+(2 if x[i-1]==y[j-1] else -3):
            u.append(x[i-1]);v.append(y[j-1]);i-=1;j-=1
        elif d[i][j]==d[i-1][j]-4:
            u.append(x[i-1]);v.append('-');i-=1
        else:
            u.append('-');v.append(y[j-1]);j-=1
    m=sum(a==b for a,b in zip(u,v))
    return dict(score=best,q0=i,q1=i1,t0=j,t1=j1,matches=m,columns=len(u),identity=round(m/max(1,len(u)),6),
                q_aligned=''.join(u[::-1]),t_aligned=''.join(v[::-1]))
def historical():
    clones=dict(fasta(refs/'historical.fa'))
    ids=['AB0'+str(i)+'.1' for i in range(13877,13885)]
    names=['7A1-1','7A1-2','7C8','8D10','9E3','I-21R','2DA-4','DH52']
    checks=[2858253160,267914633,3562429305,3221745240,3815491417,2758652733,3076359776,1522449152]
    meta=[]
    for acc,name,check in zip(ids,names,checks):
        s=clones[acc]; v=0
        for c in s:v=(v*31+ord(c))%2**32
        assert v==check
        meta.append(dict(accession=acc,clone=name,bases=len(s),sha256=hashlib.sha256(s.encode()).hexdigest(),url='https://www.ncbi.nlm.nih.gov/nuccore/'+acc))
    save('clone-sources',meta)
    g=c169(); k,a,b=seeds()['843']
    rows=[]
    for typ,lo,hi in [('core',a+148,a+276),('original',a,b),('extended',a-300,b+300)]:
        for acc,name in zip(ids,names):
            z=local(g[k][lo:hi],clones[acc])
            rows.append(dict(region=typ,clone=name,accession=acc,id=k,start0=lo+z['q0'],end0=lo+z['q1'],**z))
    save('clone-comparison',rows)
    # Count previous 25-mer hit intervals intersecting the independent clone scan.
    prev=load(base/'matches-843.tsv')
    for tag in targets():
        rr=list(paf(tag+'-historical'))
        for h in rr:
            h['identity']=h['match']/h['columns']
        for n,ident in [(80,.75),(100,.8),(125,.85)]:
            hits=list(nonredundant(h for h in rr if passed(h,n,ident)))
            if (n,ident)==(100,.8):
                save('family-'+tag,[{k:h[k] for k in ('query','id','start0','end0','strand','q0','q1','match','columns','identity')} for h in hits])
                if tag=='C169':
                    with (out/'sine-like.bed').open('w') as bed:
                        for h in sorted(hits,key=lambda x:(x['id'],x['start0'])):
                            print(h['id'],h['start0'],h['end0'],h['query'],round(h['identity']*1000),h['strand'],sep='\t',file=bed)
            def shared(r):
                return any(r['id']==h['id'] and int(r['hit_start0'])<h['end0'] and int(r['hit_end0'])>h['start0'] for h in hits)
            yield dict(assembly=tag,min_span=n,min_identity=ident,intervals=len(hits),sequences=len(set(h['id'] for h in hits)),previous64_overlap=sum(shared(r) for r in prev) if tag=='C169' else '.')
def region_classes():
    marker=defaultdict(list)
    for row in load(base/'tracks.tsv'):
        marker[row['id']].append((int(row['start0']),int(row['end0']),row['track'],row['label']))
    features={}
    with gzip.open(next(refs.glob('GCF*feature_table.txt.gz')),'rt') as handle:
        for r in csv.DictReader(handle,delimiter='\t'):
            if r['# feature']=='CDS': features[r['locus_tag']]=r['product_accession']
    main=seeds();summary={k:dict(rank=k,id=seq,start0=a,end0=b) for k,(seq,a,b) in main.items()}
    details=[]
    for tag in [*targets(),'Dfam','controls']:
        raw=defaultdict(list)
        for r in paf(tag):
            if tag=='C169':
                seq,a,b=main[r['query']]
                if r['id']==seq and r['start0']<b and r['end0']>a:continue
            raw[r['query']].append(r)
        for q,row in summary.items():
            hits=list(nonredundant(r for r in raw[q] if passed(r)))
            row[tag+'_hits']=len(hits)
            if tag=='C169':
                counts=Counter()
                for h in hits:
                    ann=[(t,l) for a,b,t,l in marker[h['id']] if a<h['end0'] and b>h['start0']]
                    labels={t for t,l in ann}
                    genes=sorted({l for t,l in ann if t=='transcript'})
                    counts.update(labels)
                    details.append(dict(rank=q,id=h['id'],start0=h['start0'],end0=h['end0'],strand=h['strand'],query_start0=h['q0'],query_end0=h['q1'],matches=h['match'],columns=h['columns'],labels=','.join(sorted(labels)) or '.',genes=','.join(genes) or '.',products=','.join(features.get(a,'.') for a in genes) or '.'))
                for k in ['transcript','CDS','intron','tandem','Zepp']:row['other_'+k]=counts[k]
                row['other_scaffolds']=len({h['id'] for h in hits if h['id']!=main[q][0]})
    save('other-loci',details)
    ann=load(out/'dfam-index.tsv');idx={a['key']:a for a in ann}
    dfhits=[]
    for h in paf('Dfam'):
        if passed(h,60,.70):
            dfhits.append(dict(rank=h['query'],**idx[h['id']],match=h['match'],columns=h['columns'],query_start0=h['q0'],query_end0=h['q1'],target_start0=h['start0'],target_end0=h['end0']))
    save('dfam-review',dfhits)
    peps=load(out/'peptide-hits.tsv')
    for r in summary.values():
        r['peptide_matches']=','.join(sorted({x['accession'] for x in peps if x['rank']==r['rank']})) or '.'
    save('screen',summary.values())
def gaps():
    seqs=load(out/'family-windows.tsv')
    # Require mapping quality >=30 and >=170 aligned query bases of flank
    # on both sides. Report single near-coincident gaps, with boundaries.
    observations=[]
    for x in paf('orthology'):
        n=x['qlen']; r=seqs[int(x['query'])]
        if x['mapq']<30 or x['q0']>1530 or x['q1']<n-1530:continue
        q=x['q0'] if x['strand']=='+' else n-x['q1']
        t=x['start0']; calls=[]
        for size,op in re.findall(r'(\d+)([=XID])',x['cg']):
            size=int(size)
            if op=='I' and 100<=size<=280:
                left=q-1700; right=q+size-(n-1700)
                if x['strand']=='-':left,right=-right,-left
                if max(abs(left),abs(right))<=30:calls.append((t,left,right,size))
            if op!='D':q+=size
            if op!='I':t+=size
        chosen=calls[0] if len(calls)==1 else ['.']*4
        observations.append(dict(**r,target=x['id'],target_start0=x['start0'],target_end0=x['end0'],orientation=x['strand'],mapq=x['mapq'],qleft_bp=1700-x['q0'],qright_bp=x['q1']-n+1700,gap_pos0=chosen[0],left_offset=chosen[1],right_offset=chosen[2],gap_bp=chosen[3]))
    save('spanning-alignments',observations)
if __name__=='__main__':
    save('family-counts',historical())
    gaps()
    region_classes()
