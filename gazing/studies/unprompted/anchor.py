"""Reconstruct the two assembled fragments, verify unique anchors and test exact joins against the larger sample."""
from common import *
import zlib
t='E';seq=seqs(t);allseq='N'.join(seq.values())
g=seq['tig00006112']
loc=d/'case';loc.mkdir(exist_ok=True)
with (d/'EA079.fa').open() as f:trans={h.split()[0][1:]:rc(next(f).strip()) for h in f}
introns=[(6894,6914),(6915,6936),(6938,6958),(6959,6979),(6981,7002),(7003,7023),(7025,7047),(7048,7068),(7070,7091)]
assert all(g[i:i+2]=='GT' and g[j-2:j]=='AG' and 18<=j-i<=28 for i,j in introns)
gaps=[g[q:r] for (_,q),(r,_) in zip(introns,introns[1:])]
assert list(map(len,gaps))==[1,2]*4
(loc/'reference.fa').write_text('>tig00006112:6501-7500_plus\n'+g[6500:7500]+'\n')
write(loc/'predicted.tsv','number start1 end1 length next_segment',[(i+1,a+1,b,b-a,gaps[i] if i<len(gaps) else '-') for i,(a,b) in enumerate(introns)])
print('predicted internal',gaps,''.join(gaps))
A=[(6842,6866),(6886,6894),(6914,6915),(6936,6938),(6958,6959),(6979,6981),(7002,7018)]
B=[(6939,6959),(6979,6981),(7002,7003),(7023,7048),(7068,7070),(7091,7092)]
def count(x):return sum(len(re.findall('(?='+a+')',allseq)) for a in {x,rc(x)})
hits=[];pairs={}
for n,blocks,left in [(53601,A,78),(415618,B,0)]:
    key='SRR38064071_'+str(n);z=trans[key];joined=''.join(g[a:b] for a,b in blocks)
    assert joined==z[left:left+len(joined)]
    assert all(g[j:j+2]=='GT' and g[k-2:k]=='AG' for (_,j),(k,_) in zip(blocks,blocks[1:]))
    a,b=max(blocks,key=lambda ab:ab[1]-ab[0])
    assert count(g[a:b])==1 and count(joined)==0
    hits.append((key,len(z),left+1,left+len(joined),len(joined),','.join(f'{i+1}-{j}' for i,j in blocks),a+1,b,count(g[a:b]),joined))
    print(hits[-1])
    pairs[str(n)]=joined
write(loc/'contigs.tsv','source length first1_oriented last1_oriented aligned_nt reference_blocks_1based unique_first1 unique_last1 copies joined',hits)
formal={r['word'] for r in read(d/'support.csv') if r['call']=='EA079'}
# Test unmodified 12-base internal join with a 9-base flank on each side, and each observed RNA path.
pairs['model']=g[6886:6894]+''.join(gaps)+g[7091:7101]
pairs['left24']=pairs['53601'][24:48]
pairs['right24']=pairs['415618'][11:35]
if len(sys.argv)<4:sys.exit(0)
limit=int(sys.argv[3]);obs=defaultdict(set)
sources=[('SRR38064071',d/'ext/mate1.gz',limit),('SRR6486645',src/'inputs/SRR6486645.fastq.prefix',64)]
if len(sys.argv)>4 and int(sys.argv[4]):
    sources.append(('SRR38064071_R2',d/'ext2/mate2.gz',int(sys.argv[4])))
terms={**pairs,**{'probe'+str(i):w for i,w in enumerate(sorted(formal))}}
tally=[]
for run,f,mb in sources:
    z=zlib.decompressobj(31)
    seen=set();rest=b'';dig=hashlib.sha256();nlines=0
    with f.open('rb') as fh:
        for i in range(mb):
            part=fh.read(1024**2);assert len(part)==1024**2
            dig.update(part)
            while part:
                new=z.decompress(part);nlines+=new.count(b'\n');x=rest+new
                for name,j in terms.items():
                    for feat in (j,rc(j)):
                        q=feat.encode()
                        if q not in x:continue
                        for m in re.finditer(q,x):
                            a=x.rfind(b'\n@',0,m.start());b=x.find(b'\n',m.end())
                            if a<0 or b<0:continue
                            h,s=x[a+2:b].split(b'\n')[:2]
                            rid=h.split()[0].decode()
                            if q in s:obs[run,name].add((rid,s.decode()))
                rest=x[-700:];part=z.unused_data
                if z.eof:z=zlib.decompressobj(31)
    print(run,mb,dig.hexdigest(),[(key,len(obs[run,key])) for key in terms])
    for key in terms:
        reads=obs[run,key]
        tally.append((run,mb,nlines//4,dig.hexdigest(),key,terms[key],len(reads),len({x for _,x in reads}),','.join(sorted(r for r,_ in reads))))
write(loc/'read-test.tsv','run compressed_MiB records sha256 word query ids sequences matches',tally)
