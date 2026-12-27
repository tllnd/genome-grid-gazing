"""Offline self-check from the extracted archive root."""
from pathlib import Path
import subprocess,sys,hashlib,os
def sha(p):
    with open(p,'rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
d=Path('results')
for line in Path('manifest.sha256').read_text().splitlines():
    digest,name=line.split('  ',1)
    assert sha(name)==digest,name
print('Verified archive inputs.',flush=True)
files='ciliate-summary.csv ciliate-evidence.csv RNA-inputs.tsv screened.tsv concordance.tsv frame.tsv genomic-evidence.tsv quality.tsv boundary/verified.tsv boundary/full-joins.tsv probe-matches.tsv eligible-probes.tsv stage2-results.tsv stage2-candidates.tsv ciliate-atlas.html rna.tsv'.split()
before={p:sha(d/p) for p in files}
for tool in ['report','frame','ledger','augment','boundary','atlas']:
    subprocess.run([sys.executable,Path(__file__).with_name(tool+'.py'),d],check=True,stdout=subprocess.DEVNULL)
for p,v in before.items():assert sha(d/p)==v,p
print('Rebuilt and verified',len(files),'outputs including both E-135 read checks.')
