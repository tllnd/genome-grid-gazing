"""Read the local Genome Grid reference assets. Positions are 0-based, half-open."""
import sys,json,hashlib,zipfile,subprocess
from pathlib import Path
out=Path("local-data/arrays")
old=Path("local-data/conjectures")
base=Path("docs/data")
B=262144
trans=[bytes([(v>>s)&3 for v in range(256)]) for s in (6,4,2,0)]
letters=b"TCAGN"+bytes(251)
codemap=bytes("TCAG".index(chr(i).upper()) if chr(i).upper() in list("TCAG") else 4 for i in range(256))
def index(tag):
    return {c["name"]:c for c in json.loads((base/tag/"index.json").read_bytes())["chromosomes"]}
def bases(tag,c,z,a=0,b=None):
    b=c["length"] if b is None else b
    assert 0<=a<b<=c["length"]
    chrom=c["name"];i=a//B
    def get(j):
        file=base/tag/f"{chrom}-{j}.dna"
        raw=file.read_bytes() if file.exists() else z.read(f"data/hg38/blocks/{chrom}/{j}.dna")
        assert len(raw)==(min(B,c["length"]-B*j)+3)//4,(tag,chrom,j,len(raw))
        return raw
    raw=b"".join(get(j) for j in range(i,(b+B-1)//B))
    raw=raw[(a-i*B)//4:(b-i*B+3)//4]
    r=bytearray(len(raw)*4)
    for k,t in enumerate(trans):r[k::4]=raw.translate(t)
    r=r[a%4:a%4+(b-a)]
    assert len(r)==b-a
    for l,h in c["gaps"]:
        u,v=max(l,a)-a,min(h,b)-a
        if v>u:r[u:v]=b"\4"*(v-u)
    return r
def seqs(tag):
    if tag=="E":
        for ent in (old/"inputs/Epistylis_hentscheli_genome.fasta").read_bytes().split(b">")[1:]:
            name,dna=ent.split(b"\n",1)
            yield name.decode().strip(),b"".join(dna.split()).translate(codemap)
    else:
        with zipfile.ZipFile("local-data/hg38-self-host.zip") as z:
            for chrom,c in index(tag).items():yield chrom,bases(tag,c,z)
if __name__=="__main__":
    for tag in sys.argv[1:]:
        with subprocess.Popen([out/"scan",out,tag],stdin=subprocess.PIPE) as p,(out/f"{tag}-inputs.tsv").open("w") as f:
            print("id","bases","called","sha256",sep="\t",file=f)
            for name,r in seqs(tag):
                assert max(r)<=4
                print(name,len(r),len(r)-r.count(4),hashlib.sha256(r).hexdigest(),sep="\t",file=f,flush=True)
                p.stdin.write(f"{name} {len(r)}\n".encode());p.stdin.write(r)
            p.stdin.close();assert p.wait()==0
