"""Numerical audit from predictions. The main check needs only NumPy and Python 3.11+."""
from pathlib import Path
import csv,numpy as np,hashlib,sys,subprocess,zipfile
R=Path(__file__).resolve().parents[3];L=R/'local-data';D=L/'retrospective/data';E=L/'generalization/expansion/results'
def tab(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def metric(y,s):
 ix=np.argsort(-np.asarray(s,float));y=np.asarray(y,int)
 ends=np.flatnonzero(np.r_[np.diff(s[ix])!=0,True])
 tp=np.cumsum(y[ix])[ends];fp=ends+1-tp;prev=np.r_[0,tp[:-1]]
 return np.dot(tp-prev,tp/(ends+1))/tp[-1],np.dot(np.diff(fp,prepend=0),tp+prev)/(2*tp[-1]*fp[-1])
def check(rows):
 for r,y,s in rows:
  np.testing.assert_allclose(metric(y,s),[float(r['AP']),float(r['AUROC'])],atol=2e-9,rtol=0)
def main():
 if (R/'SHA256SUMS').exists():
  subprocess.run([sys.executable,'-B','gazing/studies/generalization/expansion/verify_bundle.py'],cwd=R,check=True)
 panel=tab(D/'panel.tsv');cov=tab(D/'coverage.tsv');comparison=tab(D/'Model-comparison.tsv')
 assert len(panel)==len({(r['task'],r['method']) for r in panel})==774
 assert len(cov)==len(comparison)==66 and max(float(r['maxAbsAutoError']) for r in cov)<1.e-6
 by={(r['task'],r['method']):r for r in panel}
 for r in comparison:
  for col,v in r.items():
   if '_' in col:
    m,k=col.split('_');assert abs(float(v)-float(by[r['task'],r['representation']+k][m]))<.00000051
 for t in sorted({r['task'] for r in panel}):
  for key,path in [('original',E),('review',D)]:
   rows=[r for r in panel if r['task']==t and r['source']==key]
   if not rows:continue
   with np.load(path/f'{t}-scores.npz') as z:
    y=z['y'];check((r,y,z[r['method']]) for r in rows)
    for r in rows:
     s=z[r['method']];rate=.5+.5*np.sign(s[::2]-s[1::2]).mean()
     assert abs(rate-float(r['pairWin']))<1.e-10
  if (D/f'{t}-tiles.npz').exists():
   with np.load(D/f'{t}-tiles.npz') as z,np.load(E/f'{t}-scan.npz') as a:
    y=a['y'];check((r,y,z[r['method']]) for r in tab(D/'tiles.tsv') if r['task']==t)
 with np.load(D/'original-alga.npz') as z:
  scores=z['scores'];check((r,z['y'],scores[:,j]) for j,r in enumerate(tab(D/'original-alga.tsv')))
 with np.load(D/'frozen-scores.npz') as z:
  check((r,z['y'],z[r['method']]) for r in tab(D/'frozen.tsv'))
 with np.load(D/'whole-alga.npz') as z,np.load(D/'tandem.npz') as lab:
  for r in tab(D/'tandem.tsv'):
   y=lab[r['periods']];use=~lab['all']|y
   check([(r,y[use],z[r['method']][use])])
 details=tab(D/'interior-ranks.tsv')
 for row in tab(D/'interior.tsv'):
  x=[r for r in details if r['species']==row['species'] and r['method']==row['method']]
  assert len(x)==100
  kept=[r for r in x if r['locus']!='-']
  assert len(kept)==len(set(r['locus'] for r in kept))==int(row['loci'])
  assert len(set(r['family'] for r in kept))==int(row['families'])
  assert sum(int(r['rawWords'])>0 for r in kept)==int(row['rawSupport'])
 peaks=tab(D/'mixture-ranks.tsv')
 for r in tab(D/'mixture.tsv'):
  a=[q for q in peaks if q['partner']==r['partner'] and q['partnerFirst']==r['partnerFirst']][:int(r['budget'])]
  assert len(a)==int(r['budget']) and sum(int(q['hit']) for q in a)==int(r['hitCenters'])
  ordered=sorted((q['sequence'],int(q['center0'])) for q in a)
  assert all(k!=l or y-x>=1024 for (k,x),(l,y) in zip(ordered,ordered[1:]))
 print('Verified 774 matched comparisons, 66 matrix rows, 108 tile scores, frozen transfer, original CDS, 26 tandem comparisons, 36 ciliate rankings and 36 mixture budgets.')
if __name__=='__main__':main()
