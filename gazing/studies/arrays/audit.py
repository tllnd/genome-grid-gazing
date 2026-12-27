# Repeat and gene context for motif and graph hits. No expression data enter the scan.
from read import index,base,old,out,bases,letters,zipfile
from rank import table,save
import collections,gzip,bisect,json,hashlib,csv
m=index("hg38")
z=zipfile.ZipFile("local-data/hg38-self-host.zip")
def path(s,n,e):
    # Independently reconstruct the parse via forward recursion from the reported start.
    from functools import lru_cache
    @lru_cache(None)
    def rec(p,r,d):
        if s[p:p+2]!="GT":return None
        for j in range(p+18,min(len(s),p+28)+1):
            if s[j-2:j]!="AG":continue
            if r==1:
                if j==len(s):return [(p,j)]
                continue
            later=rec(j+d,r-1,3-d)
            if later:return [(p,j)]+later
    v=rec(0,n,e);assert v and len(v)==n
    return v
targets=[]
for r in table("hg38-structural.tsv"):
    targets.append((r["label"],r["id"],int(r["start"]),int(r["end"]),r["strand"],int(r["units"]),int(r["first"])))
k=len(targets)
for r in table("hg38-calls.tsv"):
    a=int(r["start"]);targets.append(("graph"+r["rank"],r["id"],a,a+int(r["width"]),".",0,0))
loc=collections.defaultdict(list)
for i,(_,c,a,b,*_) in enumerate(targets):loc[c].append((a,b,i))
byStart={c:sorted(v) for c,v in loc.items()}
def touching(c,u,v):
    if c not in byStart:return
    # Largest interval retained is <=4096.
    assert longest<=4096
    p=bisect.bisect_left(byStart[c],(u-longest,))
    for j in range(p,len(byStart[c])):
        a,b,i=byStart[c][j]
        if a>=v:break
        if u<b:yield i
longest=max(b-a for _,c,a,b,*_ in targets)
rmsk=collections.defaultdict(set); covered=[set() for x in targets]
with gzip.open(old/"inputs/rmsk.txt.gz","rt") as f:
    for line in f:
        t=line.split('\t',14);c=t[5]
        if c not in loc:continue
        a,b=int(t[6]),int(t[7])
        for i in touching(c,a,b):
            rmsk[i].add(t[11]+"/"+t[10])
            covered[i].update(range(max(a,targets[i][2]),min(b,targets[i][3])))
genes=collections.defaultdict(set);intronic=collections.defaultdict(set)
exactIntrons=collections.defaultdict(set);exactTiny=collections.defaultdict(set)
with gzip.open(old/"inputs/wgEncodeGencodeCompV44.txt.gz","rt") as f:
    for t in csv.reader(f,delimiter="\t"):
        for i in touching(t[2],int(t[4]),int(t[5])):
            _,_,a,b,d,*_=targets[i]
            xs=list(zip(map(int,t[9].rstrip(",").split(",")),map(int,t[10].rstrip(",").split(","))))
            genes[i].add(t[12]+t[3])
            for (_,l),(h,_) in zip(xs,xs[1:]):
                if l<=a and b<=h:intronic[i].add(t[1])
                if a<=l and h<=b and d==t[3] and 18<=h-l<=28:exactIntrons[i].add((l,h))
            for l,h in xs[1:-1]:
                if a<=l and h<=b and d==t[3] and h-l in (1,2):exactTiny[i].add((l,h))
def join(s):return ",".join(sorted(s)) or "-"
rows=[]
for i,(name,c,a,b,d,n,e) in enumerate(targets):
    s=bases("hg38",m[c],z,a,b).translate(letters).decode()
    assert "N" not in s
    h=hashlib.sha256(s.encode()).hexdigest()
    if d=="-":s=s[::-1].translate(str.maketrans("ACGT","TGCA"))
    widths="-"
    if n:
        widths=",".join(str(v-u) for u,v in path(s,n,e))
    def score(j):return sum(x==y for x,y in zip(s,s[j:]))/(len(s)-j)
    period=max(range(1,min(100,len(s)//2)+1),key=score)
    rows.append([name,c,a,b,d,n,widths,period,round(score(period),5),round(score(22),5),len(covered[i]),join(rmsk[i]),join(genes[i]),join(intronic[i]),len(exactIntrons[i]),len(exactTiny[i]),h])
cols="label id start end strand units intronSizes topLag1to100 identityAtTop identity22 repeatMaskerBases repeatTypes v44Genes v44ContainingIntrons v44ShortIntrons v44TinyExons sha256"
save("human-motifs.tsv",cols,rows[:k]);save("human-graph.tsv",cols,rows[k:])
for group in (rows[:k],rows[k:]):
    print(len(group),"distinct",len({r[-1] for r in group}),"rmsk",sum(r[10]>0 for r in group),"high_identity",sum(r[8]>=.8 for r in group),"intronic",sum(r[13]!='-' for r in group),"common lags",collections.Counter(r[7] for r in group).most_common(8))
matches=[]
for tag in ("hg38","sacCer3"):
    windows=collections.Counter()
    for r in table(tag+"-windows.tsv"):windows[r["width"]]+=int(r["n"])
    regions=table(tag+"-spans.tsv");seqs=table(tag+"-inputs.tsv")
    proxies=table(tag+"-structural.tsv")
    overlap=0
    for r in table(tag+"-calls.tsv"):
        center=int(r["start"])+int(r["width"])//2
        overlap+=any(t["id"]==r["id"] and int(t["start"])-128<=center<int(t["end"])+128 for t in proxies)
    matches.append([tag,len(seqs),sum(int(r['called']) for r in seqs),*[windows[str(w)] for w in (256,1024,4096)],max(int(r["maxUnits"]) for r in regions),len(proxies),overlap])
save("scan-summary.tsv","reference chromosomes calledBases n256 n1024 n4096 longestChain matchingIntervals top100Near",matches)
