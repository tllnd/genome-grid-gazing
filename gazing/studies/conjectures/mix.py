"""Exploratory fixed-budget fusion. Alternately admit nonredundant calls, lag first."""
from common import *
output=[]
for tag,suffix in [('S','short'),('E','wide')]:
    d=root/tag;labels=tab(d/'labels.tsv');lists=collections.defaultdict(list)
    for r in tab(d/'rank.tsv'):lists[r['method']].append(r)
    for other in ['dna_'+suffix,'audio_'+suffix]:
        chosen=[];B=int(lists['lag'][0]['budget'])
        for pair in zip(lists['lag'],lists[other]):
            for r in pair:
                if len(chosen)>=B:break
                if not any(t['id']==r['id'] and int(t['start'])<int(r['end'])+1000 and int(r['start'])<int(t['end'])+1000 for t in chosen):chosen.append(r)
        assert len(chosen)==B
        hits=set();fam=set()
        for r in chosen:
            x=int(r['center']);options=[]
            for i,t in enumerate(labels):
                if t['id']!=r['id'] or i in hits:continue
                a,b=int(t['start']),int(t['end'])
                err=max(0,a-x,x-b+1)
                if err<=128:options.append((err,abs(a+b-1-2*x),i))
            if options:
                i=min(options)[-1];hits.add(i);fam.add(labels[i].get('family',i))
        output.append([tag,other,B,sum(t['method']=='lag' for t in chosen),len(hits),len(fam)])
put(root/'mix.tsv','ref second budget lag_calls loci families',output)
