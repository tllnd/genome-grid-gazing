"""Exploratory cross-species sequence similarity follow-up with unchanged clustering criteria."""
from screen import here,rows,hashlib
import sys,subprocess,csv
from pathlib import Path
root=Path(sys.argv[1])
e=root/'input/E.fa'
assert hashlib.sha256(e.read_bytes()).hexdigest()==next(r['sha256'] for r in rows(here/'sources.tsv') if r['tag']=='E')
genome={r.split('\n',1)[0].split()[0]:''.join(r.split('\n')[1:]).upper() for r in e.read_text().split('>')[1:]}
fasta=root/'combined.fa'
C=rows(root/'C/targets.tsv')
E=rows(here/'epistylis.tsv')
with fasta.open('w') as f:
    for i,r in enumerate(E):
        f.write('>E'+str(i)+'\n'+genome[r['id']][int(r['start']):int(r['end'])]+'\n')
    f.write((root/'C/structural.fa').read_text().replace('>','>C'))
counts={'CC':0,'EE':0,'CE':0}
with (root/'C/similarity.tsv').open('w') as f,subprocess.Popen(['minimap2','-t','1','-x','ava-ont','-k','11','-w','5','-m','35','-c',fasta,fasta],stdout=subprocess.PIPE,text=True) as p:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('C_label C_family E_label E_family matches aligned shorter covered passes'.split())
    for line in p.stdout:
        t=line.split('\t')
        if t[0]==t[5]:continue
        counts[''.join(sorted([t[0][0],t[5][0]]))]+=1
        if t[0][0]==t[5][0]:continue
        c,e=sorted((t[0],t[5]))
        i,j=int(c[1:]),int(e[1:])
        n=min(int(t[1]),int(t[6]))
        m=min(int(t[3])-int(t[2]),int(t[8])-int(t[7]))
        w.writerow((i,C[i]['family'],j,E[j]['family'],t[9],t[10],n,m,int(int(t[9])>=.8*int(t[10]) and m>=.8*n)))
    assert p.wait()==0
d=rows(root/'C/similarity.tsv')
print(len(d),'cross alignments',len(set(r['C_family'] for r in d if r['passes']=='1')),'families with links.')
print(counts)
assert counts['CC']>0 and counts['EE']>0
(root/'C/alignment-counts.tsv').write_text('pair\talignments\n'+''.join(f'{k}\t{v}\n' for k,v in counts.items()))
