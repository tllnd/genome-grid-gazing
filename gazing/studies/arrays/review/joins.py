from evidence import *
import zipfile,subprocess,itertools,statistics,functools
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from read import bases,index,letters,seqs
z=zipfile.ZipFile("local-data/hg38-self-host.zip")
meta=index("hg38")
def dna(c,x,y):
    assert x>=0
    return bases("hg38",meta[c],z,x,y).translate(letters).decode()
def rc(s):return s.translate(str.maketrans('TCAG','AGTC'))[::-1]
def canon(s):return min(s,rc(s))
def core(widths):
    return max([0]+[len(list(g)) for yes,g in itertools.groupby(widths,lambda w:20<=w<=22) if yes])
def paths(s,n,first):
    # Compare paths with fixed boundaries, intron count and first gap. Check the proposed frame.
    @functools.lru_cache(None)
    def go(i,m,e,prior):
        if not s.startswith('GT',i):return []
        opts=[]
        for j in range(i+18,min(i+28,len(s))+1):
            if not s[j-2:j]=='AG': continue
            small=int(20<=j-i<=22)
            if m==1:
                if j==len(s):opts.append((1,0,0,small,small))
                continue
            part=s[j:j+e]
            st=int(e==2 and bool(prior) and prior+part in ('TAA','TGA','TAG'))
            nxt=go(j+e,m-1,3-e,part if e==1 else '')
            if nxt:
                count,lo,hi,a,b=nxt
                opts.append((count,lo+st,hi+st,a+small,b+small))
        if not opts:return []
        return sum(w[0] for w in opts),min(w[1] for w in opts),max(w[2] for w in opts),min(w[3] for w in opts),max(w[4] for w in opts)
    return go(0,n,first,'')
def narrow(s):
    dp={}
    for i in range(len(s)-20,-1,-1):
        if s[i:i+2]!='GT':continue
        for e in [1,2]:
            dp[i,e]=max([0]+[1+dp.get((j+e,3-e),0) for j in range(i+20,min(i+22,len(s))+1) if s[j-2:j]=='AG'])
    return max(dp.values(),default=0)
def probes():
    checks=[];results=[]
    def add(label,kind,word):
        assert len(word)==30 and 'N' not in word
        checks.append(dict(label=label,kind=kind,word=canon(word)))
    for r,t in zip(H,rows(base/'hg38-structural.tsv')):
        tag=r["label"];assert tag==t["label"]
        x,y=int(r["start"]),int(r["end"])
        ext=dna(r['id'],x-15,y+15)
        if r['strand']=='-':ext=rc(ext)
        s=ext[15:-15]
        widths=[int(w) for w in r['intronSizes'].split(',')]
        exons=[];i=0;e=int(t['first'])
        for h,w in enumerate(widths):
            j=i+w
            assert s[i:i+2]=='GT' and s[j-2:j]=='AG'
            if h<len(widths)-1:
                exons.append(s[j:j+e]);i=j+e;e=3-e
        assert j==len(s)
        joined=''.join(exons)
        for j in range(len(exons)-19):add(tag,'internal',''.join(exons[j:j+20]))
        bounded=ext[:15]+joined+ext[-15:]
        add(tag,'left',bounded[:30]);add(tag,'right',bounded[-30:])
        full=exons[1:] if len(exons[0])==2 else exons
        codons=[a+b for a,b in zip(full[::2],full[1::2])]
        stops=sum(c in ['TGA','TAG','TAA'] for c in codons)
        count,lo,hi,smallMin,smallMax=paths(s,len(widths),int(t['first']))
        assert lo<=stops<=hi
        results.append(dict(label=tag,units=len(widths),joinedLength=len(joined),in20to22=sum(20<=i<=22 for i in widths),run20to22=core(widths),longestAny20to22=narrow(s),codons=len(codons),distinctCodons=len(set(codons)),standardStops=stops,nonterminalStops=sum(c in ['TGA','TAG','TAA'] for c in codons[:-1]),fixedEndPaths=count,minStops=lo,maxStops=hi,minCentral=smallMin,maxCentral=smallMax))
    # Independent controls from ordinary splice junctions across these intervals.
    with gzip.open(inp/'wgEncodeGencodeCompV50.txt.gz','rt') as f:
        for line in f:
            t=line.split('\t')
            if t[2] not in idx:continue
            for x,y,k,d in use(t[2],int(t[4]),int(t[5])):
                if t[3]!=d:continue
                spans=list(zip(map(int,t[9].rstrip(',').split(',')),map(int,t[10].rstrip(',').split(','))))
                for (a,b),(c,h) in zip(spans,spans[1:]):
                    if b<=x and y<=c and b-a>=15 and h-c>=15:
                        add(H[k]['label'],'ordinary',dna(t[2],b-15,b)+dna(t[2],c,c+15))
    save('structure',results)
    save('probes',checks)
    (out/'words.txt').write_text(''.join(a+'\n' for a in sorted(set(v['word'] for v in checks))))
    for r in results:print(r['label'],r['in20to22'],r['units'],r['longestAny20to22'],r['codons'],r['distinctCodons'],r['standardStops'],r['fixedEndPaths'],r['minStops'],r['maxStops'])
def scan(n):
    with (out/(n+'-hits.tsv')).open('w') as output:
        cmd=[str(out/'words'),str(out/'words.txt'),n]
        if n=='genome':
            with subprocess.Popen(cmd,stdout=output,stdin=subprocess.PIPE) as p:
                for name,s in seqs('hg38'):
                    p.stdin.write(f'{name} {len(s)}\n'.encode());p.stdin.write(s)
                p.stdin.close();assert p.wait()==0
        else:
            src=inp/(n+'.fa.gz')
            assert hashlib.md5(src.read_bytes()).hexdigest()==Path(str(src)+'.md5').read_text().split()[0]
            with subprocess.Popen(['gzip','-dc',str(src)],stdout=subprocess.PIPE) as g:
                subprocess.run(cmd,stdin=g.stdout,stdout=output,check=True)
                assert g.wait()==0
if __name__=='__main__':
    for what in sys.argv[1:]:
        if what=='probes':probes()
        else:scan(what)
