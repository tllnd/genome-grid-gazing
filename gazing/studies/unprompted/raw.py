"""Independent of ranking, query the expanded Epistylis mate-1 prefix. The added reads are from the same library as the RNA assembly."""
from common import *
import zlib, subprocess as sp
n=int(sys.argv[3])*1024**2
meta=hashlib.sha256()
with (d/'ext/mate1.gz').open('rb') as f,(d/'more.tsv').open('wb') as fo,(d/'n.txt').open('wb') as fe,sp.Popen([d/'match',d/'combined.txt'],stdin=sp.PIPE,stdout=fo,stderr=fe) as p:
    stream=zlib.decompressobj(31)
    p.stdin.write(b'!raw_SRR38064071\n')
    rest=b''
    while n:
        part=f.read(min(1024**2,n))
        if not part:raise RuntimeError(n)
        n-=len(part);meta.update(part)
        while part:
            buf=rest+stream.decompress(part)
            cnt=buf.count(b'\n')
            stop=len(buf)
            for _ in range(cnt%4+1):stop=buf.rfind(b'\n',0,stop)
            p.stdin.write(buf[:stop+1]);rest=buf[stop+1:]
            part=stream.unused_data
            if stream.eof:stream=zlib.decompressobj(31)
    p.stdin.close()
    assert p.wait()==0
(d/'extra.sha256').write_text(meta.hexdigest()+'  first_'+sys.argv[3]+'_MiB_SRR38064071_1.fastq.gz\n')
print((d/'n.txt').read_text())
