"""Measure exact continuations from joined sequence into unique downstream DNA at out-of-model arrays."""
from util import *
import zlib
d=Path(sys.argv[1]);seq={k:s.decode() for k,s in records(d/'old/E.fa')}
labels={r['key']:r for r in csv.DictReader((d/'ciliate-evidence.csv').open())}
info={}
for a in read(d/'epistylis-outside.tsv'):
    if 'right' not in a['uniqueFlanks']:continue
    key=a['key'];r=labels[key]
    s=seq[r['record']];b=int(r['end0'])
    if r['strand']=='-':b=len(s)-int(r['start0']);s=rev(s)
    left=r['proposed_join'];right=s[b:b+3000]
    info[key]=(left,right,int(a['gapToGene']))
def rawseqs(run):
    z=zlib.decompressobj(31);q=[]
    n=next(int(r['bytes']) for r in read(d/'RNA-inputs.tsv') if r['name']=='raw_'+run)
    with (d/'inputs'/(run+'.fastq.prefix')).open('rb') as src:
        buf=src.read(n)
    while buf:
        q.append(z.decompress(buf));buf=z.unused_data;z=zlib.decompressobj(31)
    text=b''.join(q).split(b'\n')
    for j in range(0,len(text)-4,4):
        yield text[j].split()[0][1:].decode(),text[j+1]
hits=[];bridges=[]
for run in ('SRR38064071','SRR6486645'):
    needed={word:(k,revflag) for k,(left,right,gap) in info.items() for word,revflag in [((left[-10:]+right[:20]).encode(),0),(rev(left[-10:]+right[:20]).encode(),1)]}
    regex=re.compile(b'|'.join(needed))
    for mode,records1 in [('assembly',records(d/'inputs'/(run+'.contigs.fa.zst'))),('raw',rawseqs(run))]:
        for name,seq0 in records1:
            for m in regex.finditer(seq0):
                k,revflag=needed[m[0]]
                left,right,gap=info[k]
                x=rev(seq0.decode()) if revflag else seq0.decode()
                split=(len(x)-m.end() if revflag else m.start())+10
                a=next((i for i in range(min(len(left),split)) if x[split-1-i]!=left[-1-i]),min(len(left),split))
                b=next((i for i in range(min(len(right),len(x)-split)) if x[split+i]!=right[i]),min(len(right),len(x)-split))
                assert a>=10 and b>=20
                # Check whether a 18-28 nt GT-AG gap explains the next RNA bases.
                good=[]
                for size in range(18,29):
                    seq2=right[b+size:]
                    nt=next((j for j,(c,h) in enumerate(zip(x[split+b:],seq2)) if c!=h),min(len(x)-split-b,len(seq2)))
                    if right[b:b+2]=='GT' and right[b+size-2:b+size]=='AG' and nt>=15 and a>=15:
                        good.append((nt,size))
                if good:
                    nt,size=max(good)
                    same=sum(1 for _ in good)
                    r=labels[k]
                    start=(int(r['end0'])+b+size+1) if r['strand']=='+' else int(r['start0'])-b-size
                    bridges.append([k,run,mode,name,a,b,size,nt,start,same,hashlib.sha256(x.encode()).hexdigest()])
                hits.append([k,run,mode,name,a,b,revflag,len(x),split,max(0,b-gap) if k=='E-135' else 'NA'])
write(d/'flank-matches.tsv','key run type identifier joined_nt flank_nt reverse length split extendsIntoNeighbor',hits)
write(d/'bridges.tsv','key run type id joined_nt flank_nt gap second_exon_nt first_base_1based options sequence_sha256',bridges)
for i in sorted(set(h[0] for h in hits)):
    for run in ('SRR38064071','SRR6486645'):
        for k in ('raw','assembly'):
            v=[(x[4],x[5]) for x in hits if x[:3]==[i,run,k]]
            if v:print(i,run,k,len(v),sorted(v,reverse=True)[:5])
