"""Select natural, feature-matched control loci before any scoring."""
from common import *
import zipfile, functools, bisect
H=root/'H'
H.mkdir(exist_ok=True)
idx=json.load(open('docs/data/hg38/index.json'))
z=zipfile.ZipFile('local-data/hg38-self-host.zip')
table=[bytes(''.join('TCAG'[(v>>s)&3] for s in [6,4,2,0]),'ascii') for v in range(256)]
def gc(s):return (s.count('C')+s.count('G'))/len(s)
meta={r['name']:r for r in idx['chromosomes']}
@functools.lru_cache(512)
def block(ch,i):
    key=f'data/hg38/blocks/{ch}/{i}.dna'
    if key not in z.NameToInfo:return 'N'*262144
    data=z.read(key)
    y=bytearray(b''.join(map(table.__getitem__,data)))
    for a,b in meta[ch]['gaps']:
        x=max(0,a-i*262144);v=min(len(y),b-i*262144)
        if x<v:y[x:v]=b'N'*(v-x)
    return y.decode()
def seq(ch,a,b,ori='+'):
    if a<0 or b>meta[ch]['length']:return 'N'
    data=''.join(block(ch,i) for i in range(a//262144,(b-1)//262144+1))[a%262144:a%262144+b-a]
    return data if ori=='+' else rc(data)
def trans(t):return ''.join(seq(t[2],a,b,t[3]) for a,b in exons(t))
def exons(t):
    x=list(zip(map(int,t[9].strip(',').split(',')),map(int,t[10].strip(',').split(','))))
    return x if t[3]=='+' else x[::-1]
def stop(s):
    return next((i//3 for i in range(0,len(s)-2,3) if s[i:i+3] in ('TAG','TAA','TGA')),-1)
def srl(txs):
    long,short=txs['ENST00000572111.1'],txs['ENST00000399609.7']
    a,b=exons(long)[1];assert (a,b)==(4206726,4208104)
    assert seq('chr16',4206753,4206755)=='TC'
    p=seq('chr16',4242006,4242067,'-')
    alt=seq('chr16',a,b,'-')
    rest=trans(short)[len(seq('chr16',*exons(short)[0])):]
    s=p+alt+rest;j=len(p)+b-4206755
    assert s[j]=='G' and 'GGGGG' in s[j-4:j+5]
    deletion=s[:j]+s[j+1:];bypass=p+alt[:-226]+rest
    print('SRL',s[:3],s[j-5:j+6],j,stop(s),stop(deletion),stop(bypass),alt[-226:-224])
    assert [stop(t) for t in (s,deletion,bypass)]==[486,932,857]
    put(H/'isoforms.tsv','version stop_aa transcript',[('reference',stop(s),s),('deletion',stop(deletion),deletion),('bypass',stop(bypass),bypass)])
    return s,j
if __name__=='__main__':
    txs={};chroms=collections.defaultdict(list);repeats=collections.defaultdict(list)
    # Entire training/validation/test chromosomes excluded except chr16 for the fixed SRL case.
    allowed={'chr'+str(i) for i in range(1,11)}|{'chrX'}
    for line in gzip.open(inp/'wgEncodeGencodeCompV44.txt.gz','rt'):
        t=line.strip().split('\t')
        if t[12]=='SRL' and t[2]=='chr16':txs[t[1]]=t
        if t[2] in allowed:chroms[t[2]].append(t)
    s,j=srl(txs)
    anchors=[('25','chrX',2584025,2584154,'-','LINC03112'),('220','chrX',63428650,63428920,'-','cXnorep39')]
    targets={}
    for k,ch,a,b,d,name in anchors:
        q=seq(ch,a,b,d)
        print(name,q[:3],q[-3:],stop(q),gc(q))
        assert q[:3]=='ATG' and stop(q)==len(q)//3-1
        targets[k]=(ch,a,b,d,name,q)
    if '--verify' in sys.argv:sys.exit(0)
    for line in gzip.open(inp/'rmsk.txt.gz','rt'):
        t=line.split('\t')
        if t[5] in allowed and t[12]=='ERV1' and int(t[7])-int(t[6])>=210:
            repeats[t[5]].append((int(t[6]),int(t[7]),t[9],t[10]))
    pools=collections.defaultdict(list);g=rng('select-controls')
    for ch in sorted(allowed):
        queue=[];seen=set();coding=[]
        for t in chroms[ch]:
            a,b=int(t[6]),int(t[7]);ex=exons(t)
            if a<b:coding.extend((max(a,x),min(b,y)) for x,y in ex if max(a,x)<min(b,y))
            for ix,(x,y) in enumerate(ex):
                if a==b and y-x>=105 and (x,y,t[3]) not in seen:
                    queue.append((x,y,t[3],'25',t[12],ix));seen.add((x,y,t[3]))
                if a<b and y-x>=780 and x>a and y<b and ix>0 and ix<len(ex)-1:
                    queue.append((x,y,t[3],'281',t[12],t))
        coding=groups(coding);starts=[v[0] for v in coding]
        def overlaps(a,b):
            i=bisect.bisect_left(starts,b)-1
            return i>=0 and coding[i][1]>a
        queue.extend((x,y,d,'220',fam,0) for x,y,d,fam in repeats[ch])
        for x,y,d,k,name,extra in sorted(queue,key=lambda r:r[0]):
            if ch=='chrX' and any(x<e+5000 and y>u-5000 for _,_,u,e,_,_ in anchors):continue
            if name in ('SRL','LINC03112','DHRSX') or y-x>50000:continue
            v=seq(ch,x,y,d)
            if 'N' in v:continue
            if k=='281':
                # Splice to the remaining transcript for an equivalent downstream window.
                t=extra
                ex=exons(t);pos=ex.index((x,y))
                flank=''.join(seq(ch,u,e,d) for u,e in ex[pos+1:])[:350]
                if len(flank)<300 or 'N' in flank:continue
                for m in re.finditer('G{2,}',v[-120:]):
                    cut=len(v)-120+m.end()-1
                    run=len(m[0]);dist=abs(len(v)-cut-29)
                    w=v[cut-256:]+flank
                    loss=abs(min(5,run)-5)*.24+dist/120+abs(gc(w[:513])-gc(s[j-256:j+257]))*4+abs(len(v)-1378)/3000
                    site=x+cut if d=='+' else y-cut-1
                    pools[k].append((loss,g.random(),ch,site,site+1,d,name,w[:513]))
            else:
                ref=targets[k][-1];size=len(ref)
                for m in re.finditer('ATG',v):
                    u=m.start()
                    if len(v)-u<size-27:continue
                    length=(stop(v[u:u+size+27])+1)*3
                    if abs(length-size)>27:continue
                    a=x+u if d=='+' else y-u-length;b=a+length
                    if overlaps(a,b):continue
                    q=v[u:u+length]
                    loss=abs(length-size)/size+2*abs(gc(q)-gc(ref))
                    pools[k].append((loss,g.random(),ch,a,b,d,name,q))
    panel=[]
    from homology import screen
    for k in ['25','220','281']:
        target=targets[k] if k!='281' else ('chr16',4206754,4206755,'-','SRL',s[j-256:j+257])
        taken=collections.defaultdict(list);used=set();hashes=set();count=0
        candidates=[(-1,-1,*target)]+sorted(pools[k])
        # Filter pilot homologs before selecting controls. Screen in fixed ordered tranches.
        blacklist=screen([r[-1] for r in candidates[:2500]])
        assert '0' not in blacklist
        for pos,(_,__,ch,a,b,d,name,q) in enumerate(candidates[:2500]):
            if str(pos) in blacklist:continue
            if k!='220' and name in used:continue
            if any(abs(a-v)<5000 for v in taken[ch]):continue
            # Filter nearby copies and near-duplicate feature sequences.
            words={q[i:i+20] for i in range(0,len(q)-19)}
            if len(words&hashes)>.4*len(words):continue
            center=(a+b)//2;left=(center-2048+g.randint(-250,250))//32*32
            v=seq(ch,left,left+4096)
            if 'N' in v:continue
            hashes.update(words);used.add(name);taken[ch].append(a)
            panel.append((k,int(count==0),ch,a,b,d,name,left,q,v));count+=1
            if count==200:break
        print(k,len(pools[k]),count,flush=True)
        assert count==200
    g.shuffle(panel)
    put(H/'key.tsv','id task case chr start end strand family origin',[(i,*r[:-2]) for i,r in enumerate(panel)])
    put(H/'panel.tsv','id center span query context',[(i,(r[3]+r[4])//2-r[7],r[4]-r[3],r[-2],r[-1]) for i,r in enumerate(panel)])
