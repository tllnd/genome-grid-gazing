"""Check short family edges and reciprocal mappings without assuming orthology."""
from evidence import *
sag='GCA_040182555.1'
def reciprocal():
    rows=[r for r in load(out/'spanning-alignments.tsv') if r['gap_bp']!='.']
    g=dict(fasta(targets()[sag]))
    def interval(r):
        i=int(r['gap_pos0'])
        assert 1700<i<len(g[r['target']])-1700
        return g[r['target']][i-1700:i+1700]
    write('return',((r['site'],interval(r)) for r in rows))
    runmap(targets()['C169'],'return','return','-x asm20 -c --eqx -N 3 -p 0.3 -k13 -w6 -s 65 -z 450,200')
    refsag=familyhits(sag)
    for r in rows:
        i=int(r['gap_pos0'])
        r['family_near_gap']=int(any(x['id']==r['target'] and x['start0']<i+100 and x['end0']>i-100 for x in refsag))
        good=[h for h in paf('return') if h['query']==r['site'] and h['id']==r['seqid'] and h['strand']==r['orientation'] and
              h['start0']<=int(r['a'])-150 and h['end0']>=int(r['b'])+150 and h['q0']<=1550 and h['q1']>=1850 and h['mapq']>=30]
        r['return_mapq']=max((x['mapq'] for x in good),default=0)
        r['same_gap']=0
        for h in good:
            p=h['start0']
            for n,op in re.findall(r'(\d+)([=XID])',h['cg']):
                n=int(n)
                if op=='D' and abs(n-int(r['gap_bp']))<=5 and abs(p-(int(r['a'])+int(r['left_offset'])))<=10:r['same_gap']=1
                if op!='I':p+=n
    save('reciprocal',rows)
    print('reciprocal gaps',sum(r['same_gap'] and not r['family_near_gap'] for r in rows),len(rows))
def context():
    loci=seeds()
    g=c169()
    tracks=defaultdict(list)
    for t in load(base/'tracks.tsv'):
        if t['track'] in ('intron','CDS','exon','transcript','tandem'):
            tracks[t['id']].append((int(t['start0']),int(t['end0']),t['track'],t['label']))
    seq,a,b=loci['924']
    main=g[seq][a:b]
    results=[];queries=[]
    for tag in ['C169',sag,'GCA_937857525.1']:
        target=g if tag=='C169' else dict(fasta(targets()[tag]))
        for h in nonredundant(x for x in paf(tag) if x['query']=='924' and passed(x)):
            k=h['id'];x=h['start0'];y=h['end0'];o=h['strand']
            own=tag=='C169' and k==seq and x==a
            if own:x+=63;y=a+180
            s=strand(target[k][x-260:y+260],o)
            aln=local(g[seq][a-180:b+180],s)
            if own:
                aln=local(main[63:180],s)
                aln.update(q0=243,q1=360)
            aln['q0']-=180;aln['q1']-=180
            ann=[(l,m,n,u) for l,m,n,u in tracks[k] if l<y and m>x]
            introns=[(l,m,u) for l,m,n,u in ann if n=='intron' and l<=x and m>=y]
            row=dict(assembly=tag,id=k,start0=x,end0=y,strand=o,seed=int(own),
                     fully_intronic=int(bool(introns)) if tag=='C169' else '.',
                     genes=','.join(sorted(set(u for l,m,u in introns))) or '.',
                     nearest_splice_edge=min((min(x-l,m-y) for l,m,u in introns),default='.'),
                     **aln)
            results.append(row)
            if tag=='C169':queries.append((len(queries),s[260:-260]))
    save('context-924',results)
    write('seeds-924',queries)
    opts='-k9 -w3 -f 0.00002 -n 2 -m 18 -s 36 -p 0 -N 10000 -c --eqx -g 350 -r 120 -A 2 -B 3 -O 5,15 -E 2,1'
    for tag,p in {**targets(),'Dfam':out/'dfam.fa','historical':out/'historical.fa'}.items():
        runmap(p,'seeds-924',tag+'-924',opts)
        matches=list(nonredundant(h for h in paf(tag+'-924') if passed(h)))
        print(tag,len(matches))
        for h in matches:
            h['context']='.'
            if tag=='C169':
                h['context']=','.join(sorted(set(n for l,m,n,u in tracks[h['id']] if l<h['end0'] and m>h['start0']))) or 'intergenic'
        save('pooled-924-'+tag,matches)
    runmap(targets()['C169'],'flanks','extended-self','-x asm20 -c --eqx -N 30 -p 0.05 -k13 -w6 -s 65')
    broader=[]
    for h in paf('extended-self'):
        rank=h['query'];k,a,b=loci[rank]
        if (h['id']==k and h['start0']<b and h['end0']>a) or h['q1']<=5000 or h['q0']>=5000+b-a:continue
        broader.append({key:h[key] for key in ('query','q0','q1','strand','id','start0','end0','match','columns','mapq')})
    save('broader-duplicates',broader)
if __name__=='__main__':reciprocal();context()
