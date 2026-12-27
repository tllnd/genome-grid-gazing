"""Export small standalone JS scorer and check every score in the fungal example."""
from base import *
import shutil, subprocess as sp, zipfile, io
verify(d/'predictions.lock');verify(d/'protocol.lock')
files=Path(__file__).resolve().parent
o=d/'results';out=build/'genome-grid-scorer';out.mkdir(exist_ok=True)
shutil.copy(files.parents[2]/'model/scorer.mjs',out)
shutil.copy(files.parents[1]/'echo/graph.mjs',out)
shutil.copy(files.parents[2]/'README.md',out/'README.md')
keys=['echo28','DNA','dry','echo75']
models=json.loads((o/'coefficients.json').read_text())
params={'models':{k:models['1/'+k] for k in keys},
 'kernels':{k:banks[h].reshape(4,4,12,8).tolist() for k,h in [('echo28',28),('dry',0),('echo75',75)]}}
(out/'models.json').write_text(json.dumps(params,separators=(',',':'))+'\n')
start=0;example=dict(fasta(92))['CP061886.1'][start:start+20480]
(out/'example.fa').write_bytes(b'>CP061886.1_0_20480\n'+b'\n'.join(example[j:j+80] for j in range(0,len(example),80))+b'\n')
result=sp.check_output(['node','scorer.mjs','example.fa'],cwd=out,text=True)
rows=list(csv.DictReader(io.StringIO(result),delimiter='\t'))
src=d/'blind/92';sid=json.loads((src/'seq.json').read_text()).index('CP061886.1')
z=np.load(src/'pred.npz');meta=z['meta']
assert len(rows)==157
for key in keys:
 scores=z['fit_'+key];y=[];ys=[]
 for r in rows:
  idx,=np.flatnonzero((meta[:,0]==sid)&(meta[:,1]==int(r['start'])+start))
  y.append(float(r[key]));ys.append(scores[idx])
 np.testing.assert_allclose(y,ys,atol=1e-6,rtol=0)
 assert start+int(rows[np.argmax(y)]['start'])==meta[np.argmax(scores),1]==17792
 print(key,'max error',np.max(abs(np.array(y)-ys)),max(y))
(out/'expected.tsv').write_text(result)
with zipfile.ZipFile(o/'genome-grid-scorer.zip','w',zipfile.ZIP_DEFLATED) as zf:
 for f in sorted(out.iterdir()):
  if f.name in ['example.fa','scorer.mjs','graph.mjs','models.json','README.md','expected.tsv']:zf.write(f,f.name)
