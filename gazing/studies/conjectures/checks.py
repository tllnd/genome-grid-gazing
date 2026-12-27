"""Smoke-test the public prediction command and report retrospective controls."""
from common import *
import subprocess,tempfile
rows=tab(src/'controls.tsv')
with gzip.open('local-data/c169/input/GCF_000258705.1.fa.gz','rt') as f:
    refs={s.split()[0]:''.join(s.split()[1:]).upper() for s in f.read().split('>')[1:]}
for item in rows:
    a=int(item['start'])
    item['sequence']=refs[item['id']][a-32:a+256]
with tempfile.TemporaryDirectory() as td:
    path=Path(td)/'test.fa'
    path.write_text(''.join('>'+r['rank']+'\n'+r['sequence']+'\n' for r in rows)+'>gapped\n'+'ACGT'*60+'N'+'ACGT'*60+'\n')
    run=subprocess.check_output(['node',str(src/'predict.mjs'),str(path)],text=True)
    data=list(csv.DictReader(run.splitlines(),delimiter='\t'))
    assert len(data)==8
    out=[]
    for r in rows:
        z,=[t for t in data if t['id']==r['rank'] and t['start']=='32']
        assert abs(float(z['audio_peak'])-float(r['expected_audio']))<1e-6
        out.append([r['rank'],r['id'],r['start'],z['dna_peak'],z['audio_peak'],z['dna_21_24'],z['audio_21_24']])
    put(root/'C169.tsv','rank id start dna_peak audio_peak dna_band audio_band',out)
print('CLI passed the gap test and four archived C-169 windows')
