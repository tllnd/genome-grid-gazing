from common import *
allhits=[];summary=[];windows=[]
for t in 'EC':
    hits=defaultdict(lambda:defaultdict(list));known=set();pos=set();gen=set()
    for row in read(d/(t+'-known.tsv')):
        known.add(row['word'])
        if row['kind']=='positive':pos.add(row['word'])
    for l in (d/(t+'-hits.tsv')).open():
        run,word,name,j,score,x=l.strip().split('\t')
        if run.startswith('genome'):gen.add(word);continue
        hits[word][run].append((name,j,score,x))
    ok=lambda v:len({q[0] for q in v})>=2 and len({q[3] for q in v})>=2
    print(t,'positive control',len(pos),len(pos&hits.keys()),sum(any(ok(v) for k,v in hits[q].items() if k.startswith('raw_')) for q in pos))
    found=set(q for q,v in hits.items() if v)-known-gen
    lkup=defaultdict(lambda:[set(),set()])
    excl=known|gen
    for l in (d/(t+'-routes.tsv')).open():
        if l.startswith('word\t'):continue
        q,call,seq,a,b,strand,intr,gaps,join,left,right,oriented,null=l.rstrip().split('\t')
        if q in excl:continue
        lkup[call][0].add(q)
        if null!=q and null not in excl:lkup[call][1].add(null)
        for word,kind in [(q,'join'),(null,'shift')]:
            if word not in found or (kind=='shift' and null==q):continue
            for run,v in hits[word].items():
                allhits.append([t,call,seq,int(a)+1,b,strand,kind,word,intr,gaps,join,left,right,run,len({s[0] for s in v}),int(ok(v)),','.join(sorted({s[0] for s in v})),len(set(word)),len({word[i:i+4] for i in range(27)})])
    for m,prefix in [('echo',t+'A'),('direct',t+'D')]:
        rows=[r for r in read(d/'calls.tsv') if r['species']==t and r['method']==m]
        qs=set();ctrl=set()
        for r in rows:
            k=prefix+r['rank'].zfill(3)
            obs,neg=lkup[k];qs.update(obs);ctrl.update(neg)
            val=set(obs)&found
            windows.append([k,*r.values(),len(obs),len(val),len(neg),len(neg&found)])
        ctrl-=qs
        l=[r for r in windows if r[0].startswith(prefix) and r[9]=='1']
        summary.append([t,m,len(l),sum(r[10]=='1' for r in l),sum(r[11]>0 for r in l),len(qs),len(qs&found),len(ctrl),len(ctrl&found)])
        print(summary[-1])
    print('new',[(k,len(v),len(set(k))) for k,v in hits.items() if v and k in found][:14])
    del lkup
write(d/'support.csv','species call contig start1 end1 strand query_type word introns gaps joined left_nt right_nt sample IDs passes_raw matched_IDs alphabet_size distinct_4mers',allhits)
write(d/'outside.csv','call species method rank record start0 end0 gap_bp nearest outside far predicted_words with_RNA shifted_words shifted_hits',windows)
write(d/'counts.tsv','species method outside distant with_probe words hits shifted shifted_hits',summary)
