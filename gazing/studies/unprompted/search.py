from common import *
import subprocess as sp,zlib,shutil
meta={r['name']:r for r in read(src/'RNA-inputs.tsv')}
for t in sys.argv[3:]:
    panel=next(r['RNA_panel'].split() for r in read(src/'ciliate-summary.csv') if r['tag']==t)
    expected={}
    with (d/(t+'-hits.tsv')).open('wb') as fo,(d/(t+'-stats.txt')).open('w') as stats,sp.Popen([d/'match',d/'combined.txt'],stdin=sp.PIPE,stdout=fo,stderr=stats) as match:
        out=match.stdin
        out.write(('!genome_'+t+'\n').encode())
        with (src/'old'/(t+'.fa')).open('rb') as f:shutil.copyfileobj(f,out,1024**2)
        for k,m in meta.items():
            kind,run=k.split('_')
            if run not in panel:continue
            print(t,k,flush=True)
            expected[k]=int(m['records']);size=int(m['bytes'])
            f=src/'inputs'/(run+('.contigs.fa.zst' if kind=='contig' else '.fastq.prefix'))
            out.write(('\n!'+k+'\n').encode());out.flush()
            with f.open('rb') as fp:
                if kind=='contig':
                    assert size==f.stat().st_size and hashlib.file_digest(fp,'sha256').hexdigest()==m['sha256']
                    sp.run(['zstd','-dc',f],stdout=out,check=True)
                else:
                    buf=fp.read(size)
                    assert hashlib.sha256(buf).hexdigest()==m['sha256']
                    stream=zlib.decompressobj(31)
                    unpacked=bytearray()
                    while buf:
                        unpacked.extend(stream.decompress(buf));buf=stream.unused_data;stream=zlib.decompressobj(31)
                    lim=unpacked.count(b'\n')//4*4
                    assert lim//4==expected[k]
                    stop=len(unpacked)
                    for _ in range(unpacked.count(b'\n')-lim+1):stop=unpacked.rfind(b'\n',0,stop)
                    out.write(memoryview(unpacked)[:stop+1]);del unpacked
        out.close();assert match.wait()==0
    obs={k:int(n) for k,n in (x.split() for x in (d/(t+'-stats.txt')).read_text().splitlines())}
    assert all(obs[k]==n for k,n in expected.items())
    print(t,'verified',len(expected),'sources')
