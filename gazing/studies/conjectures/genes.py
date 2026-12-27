from common import *
import pyrodigal
assert (root/'blind.sha256').exists()
s=fa('S')
finder=pyrodigal.GeneFinder()
finder.train(*[x.encode() for x in s.values()])
genes=[]; prot=[]
for k,v in s.items():
    for g in finder.find_genes(v.encode()):
        name='ORF'+str(len(genes))
        genes.append((k,g.begin-1,g.end,g.strand,name))
        prot.append('>'+name+'\n'+g.translate().strip('*')+'\n')
put(root/'S/genes.tsv','id start end strand name',genes)
(root/'S/proteins.fa').write_text(''.join(prot))
print(len(genes),'gene predictions',pyrodigal.__version__)
