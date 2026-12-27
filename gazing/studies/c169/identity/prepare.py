from common import *
g=c169()
loci=seeds()
write("queries",((r,g[k][a:b]) for r,(k,a,b) in loci.items()))
write("extended",((r,g[k][a-300:b+300]) for r,(k,a,b) in loci.items()))
controls=[]
with (base/'tracks.tsv').open() as file:
    for r in csv.DictReader(file,delimiter='\t'):
        if r['track']=='transcript' and r['label'].startswith('COCSUDRAFT_t'):
            controls.append((r['label'],g[r['id']][int(r['start0'])-100:int(r['end0'])+100]))
write('rna',list(fasta(out/'extended.fa'))+controls)
print('RNA controls',len(controls),flush=True)
def dfam():
    name=key=clade=kind=''
    with gzip.open(refs/'Dfam-curated_only-1.embl.gz','rt') as h:
        for line in h:
            if line.startswith('ID '): key=line.split()[1].strip(';'); seq=[]; name=kind=clade=''
            if line.startswith('NM '): name=line[5:].strip()
            if line.startswith('OS '): clade=line[5:].strip()
            if line.startswith('KW '): kind=line[5:].strip()
            if line.startswith('     '): seq.append(''.join(line.split()[:-1]).upper())
            if line.startswith('//') and seq:
                s=''.join(seq)
                assert re.fullmatch('[A-Z]+',s)
                meta.append(dict(key=key,name=name,clade=clade,kind=kind,length=len(s)))
                yield key,s
meta=[]
write('dfam',dfam())
save('dfam-index',meta)
print('Dfam families',len(meta),flush=True)
write('flanks',((r,g[k][a-5000:b+5000]) for r,(k,a,b) in loci.items()))
write('organelle_zepp',fasta(base/'input'/'controls.fa'))
def sources():
    files=[*targets().values(),*sorted(refs.glob('*genomic.gff.gz')),*sorted(refs.glob('*protein.faa.gz')),
           *sorted(refs.glob('*feature_table.txt.gz')),*sorted(refs.glob('*assembly_report.txt'))]
    extra={'Dfam':('Dfam-curated_only-1.embl.gz','https://dfam.org/releases/current/families/'),
           'Rfam':('Rfam.cm.gz','https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/'),
           'Infernal':('infernal-1.1.5.tar.gz','https://eddylab.org/infernal/'),
           'Pfam':('Pfam-A.hmm.gz','https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/')}
    for p in files+[refs/f for f,url in extra.values()]:
        if p.parent==base/'input':
            key='C169'
            url='https://hgdownload.soe.ucsc.edu/hubs/GCF/000/258/705/GCF_000258705.1/'+p.name
        elif p.name.startswith(('GCA_','GCF_')):
            key=p.name[:15]
            n=key[4:13]
            folder=re.split('_(?:genomic[.]|protein[.]|feature_table[.]|assembly_report[.])',p.name)[0]
            url='https://ftp.ncbi.nlm.nih.gov/genomes/all/'+'/'.join([key[:3],n[:3],n[3:6],n[6:],folder,p.name])
        else:
            key=next(k for k,(f,u) in extra.items() if f==p.name)
            url=extra[key][1]+p.name
        with p.open('rb') as h:
            yield dict(source=key,file=p.name,sha256=hashlib.file_digest(h,'sha256').hexdigest(),url=url)
save('sources',sources())
