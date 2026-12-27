"""Conservative exact peptide evidence, limited to codons in a peak."""
from common import *
import itertools,math
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def translate(s):return ''.join(code[s[i:i+3]] for i in range(0,len(s)-2,3))
def entropy(x):return -sum(n/len(x)*math.log2(n/len(x)) for n in Counter(x).values())
def peptides():
    g=c169(); cds=defaultdict(list)
    for line in gzip.open(next((base/'input').glob('*augustus*')),'rt'):
        f=line.split('\t')
        if f[2]=='CDS':
            cds[re.search(r'transcript_id "([^"]+)"',f[8])[1]].append((f[0],int(f[3])-1,int(f[4]),f[6],int(f[7])))
    for rank,(k,a,b) in seeds().items():
        for tx,exons in cds.items():
            if exons[0][0]!=k or not any(x<b and y>a for _,x,y,_,_ in exons):continue
            ori=exons[0][3]
            blocks=sorted(exons,reverse=ori=='-')
            seq=''.join(strand(g[k][x:y],ori) for _,x,y,_,_ in blocks)
            positions=[i for _,x,y,_,_ in blocks for i in (range(x,y) if ori=='+' else range(y-1,x-1,-1))]
            offset=blocks[0][4]
            aa=translate(seq[offset:])
            within=[i for i in range(len(aa)) if all(a<=j<b for j in positions[i*3+offset:i*3+offset+3])]
            if within:yield rank,tx,aa[within[0]:within[-1]+1].strip('*')
def main():
    queries=list(peptides())
    write('augustus-peptides',((r+'_'+tx,x) for r,tx,x in queries))
    # Require >=18 consecutive residues, at least 8 residue types and
    # entropy >=2.7 bits. The same segments can be shared by paralogs.
    index=defaultdict(list)
    for rank,tx,x in queries:
        for i in range(len(x)-17):
            s=x[i:i+18]
            if len(set(s))>=8 and '*' not in s and entropy(s)>=2.7:index[s].append((rank,tx,x,i))
    best={}
    for path in sorted(refs.glob('*protein.faa.gz')):
        lib=path.name[:15]
        for acc,y in fasta(path):
            for j in range(len(y)-17):
                for rank,tx,x,i in index.get(y[j:j+18],()):
                    l=i; a=j
                    while l and a and x[l-1]==y[a-1]:l-=1;a-=1
                    n=i+18-l
                    while l+n<len(x) and a+n<len(y) and x[l+n]==y[a+n]:n+=1
                    key=(rank,tx,lib,acc)
                    if key not in best or n>best[key]['identical_aa']:
                        best[key]=dict(rank=rank,tx=tx,assembly=lib,accession=acc,window_aa=len(x),identical_aa=n,query_start0=l,target_start0=a,segment=x[l:l+n])
    save('peptide-hits',sorted(best.values(),key=lambda r:(r['rank'],r['assembly'],-r['identical_aa'])))
    print(len(queries),len(set(r for r,_,x in queries)),'translated')
    print('Supported ranks',sorted(set(x[0] for x in best)))
if __name__=='__main__':main()
