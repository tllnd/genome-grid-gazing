"""Count consecutive internal exons per transcript, without imposing ciliate intron lengths."""
from read import out,old,index
import gzip,csv,collections
from itertools import groupby
ids=set(index("hg38"))
rows=[]
counts=collections.Counter()
with gzip.open(old/"inputs/wgEncodeGencodeCompV44.txt.gz","rt") as f:
    for t in csv.reader(f,delimiter="\t"):
        if t[2] not in ids: continue
        counts["records"]+=1
        if int(t[8])<3:continue
        counts["has_internal"]+=1
        cds=tuple(map(int,t[6:8]))
        xs=list(zip(map(int,t[9].rstrip(",").split(",")),map(int,t[10].rstrip(",").split(","))))
        assert len(xs)==int(t[8])
        if t[3]=="-":xs.reverse()
        def gap(p,q): return max(p[0],q[0])-min(p[1],q[1])
        tiny=[b-a for a,b in xs[1:-1]]
        if min(tiny)>30: continue
        for limit in (2,6,15,27,30):
            small=[0<k<=limit for k in tiny]
            if not any(small):continue
            counts[f"has_{limit}"]+=1
            i=1
            for flag,group in groupby(small):
                n=len(list(group))
                if flag and (n>=2 or limit==2):
                    use=xs[i:i+n];starts=[a for a,b in use];ends=[b for a,b in use]
                    lens=[b-a for a,b in use]
                    gaps=[gap(xs[j-1],xs[j]) for j in range(i,i+n+1)]
                    alt=limit==2 and all(u!=v for u,v in zip(lens,lens[1:]))
                    rows.append([limit,t[12],t[1],t[2],min(starts),max(ends),t[3],n,",".join(map(str,lens)),",".join(map(str,gaps)),int(min(starts)>=cds[0] and max(ends)<=cds[1]),int(alt),i+1])
                i+=n
rows.sort(key=lambda r:(r[0],-r[7],-r[10],r[1],r[2]))
with open(out/"transcripts.tsv","w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("limit gene transcript id start end strand count sizes introns withinCDS alternating12 exonIndex".split())
    w.writerows(rows)
print(counts)
for k in (2,6,15,27,30):
    p=[r for r in rows if r[0]==k and r[7]>=2]
    print(k,len(p),len(set(r[1] for r in p)),len({(r[3],r[4],r[5],r[6]) for r in p}),"top",p[:2])
with open(out/"summary-transcripts.tsv","w") as f:
    print("maxExon","transcriptRecords","hasInternal","hasAtLeastOne","hasAdjacent","distinctGeneLabels","longestRun","longestRunWithinCDS",sep="\t",file=f)
    for k in (2,6,15,27,30):
        p=[r for r in rows if r[0]==k]
        print(k,counts["records"],counts["has_internal"],counts[f"has_{k}"],len({(r[3],r[2]) for r in p if r[7]>=2}),len({r[1] for r in p if r[7]>=2}),max([1]+[r[7] for r in p]),max([1]+[r[7] for r in p if r[10]]),sep="\t",file=f)
