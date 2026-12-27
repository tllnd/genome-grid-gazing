from common import *
import zipfile,itertools
rng=np.random.default_rng(20261220)
hg=root/'docs/data/hg38'
bundle=zipfile.ZipFile(root/'local-data/hg38-self-host.zip')
chrom={r['name']:r for r in json.loads((hg/'index.json').read_text())['chromosomes']}
info=folds(152)
def decode(c):
 n=chrom[c]['length'];v=np.empty(n,np.uint8)
 lut=np.array([[(i>>j)&3 for j in (6,4,2,0)] for i in range(256)],np.uint8)
 for i in range(0,n,262144):
  file=hg/f'{c}-{i//262144}.dna'
  data=file.read_bytes() if file.exists() else bundle.read(f'data/hg38/blocks/{c}/{i//262144}.dna')
  v[i:i+262144]=lut[np.frombuffer(data,np.uint8)].ravel()[:min(n-i,262144)]
 for l,r in chrom[c]['gaps']:v[l:r]=4
 return v
def seq(p):
 return genome[p[:,None]+np.arange(-267,256)]
def comp(seqs):
 seqs=seqs[:,11:]
 return ((seqs==1)|(seqs==3)).sum(1),((seqs[:,:-1]==1)&(seqs[:,1:]==3)).sum(1)
def valid(p,used):
 return not any(abs(p-z)<544 for j in [p//544-1,p//544,p//544+1] for z in used[j])
