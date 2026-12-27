from common import *
import subprocess as sp,zlib
manifest=[];counts=collections.Counter();quality=collections.Counter()
with (temp/'exact.tsv').open('wb') as fout,sp.Popen([temp/'exact',temp/'words.txt'],stdin=sp.PIPE,stdout=fout) as proc:
 for path in sorted(raw.glob('*.0')):
  if path.stat().st_size!=4194304:continue
  head=path.with_suffix('.h').read_text()
  assert 'bytes 0-4194303/' in head, path
  u=path.read_bytes();seq=b''
  while u:
   z=zlib.decompressobj(31);seq+=z.decompress(u);u=z.unused_data
  tail=seq.rfind(b'\n@')
  # Find a header at a FASTQ record boundary. Quality strings can start with @.
  parts=seq.split(b'\n');n=(len(parts)-1)//4
  assert parts[0].startswith(b'@') and all(x.startswith(b'@') for x in parts[0:n*4:4])
  proc.stdin.write(b':'+path.stem.encode()+b'\n'+b'\n'.join(parts[:n*4])+b'\n')
  manifest.append([path.stem,path.stat().st_size,n,sha(path)])
 proc.stdin.close();assert proc.wait()==0
for l in (temp/'exact.tsv').read_text().splitlines():
 run,j,q=l.split();counts[j,run]+=1;quality[j,run]+=int(q)>=20
save(o/'readPrefixes.tsv','run compressedBytes completeReads sha256',manifest)
save(o/'readMatches.tsv','id run reads Q20',[[j,run,c,quality[j,run]] for (j,run),c in sorted(counts.items())])
print('prefixes and reads',len(manifest),sum(r[2] for r in manifest))
