"""Secondary controls and consistency checks. No changes to fitted models."""
from common import *
from compare import pairwin
seen=set();ctcf=set()
with (dat/'ccre.bed').open() as f:
 for line in f:
  c,l,r,donor,name,cat=line.strip().split()
  if 'CTCF-bound' in cat:ctcf.add(name)
human=['PLS','pELS','dELS','CTCF-only','denseTF','promVsDistal']
sensitivity=[];overview=[];bychr=[];quality=[]
for task in human+['wormClass','wormLocal']:
 ds=np.load(o/(task+'-scores.npz'));sel=str(ds['chosen']);group=ds['group'];y=ds['y'];seq=table(o/(task+'.tsv'));labels=[seq[i] for i in ds['testrows']]
 assert np.array_equal(y,[int(r['label']) for r in labels])
 pred={r['method']:ds[r['method']] for r in table(o/(task+'-metrics.tsv'))}
 checks=table(o/(task+'-metrics.tsv'));conditions={'all':np.ones(len(y),bool)}
 if task in human:
  aux=np.load(o/(task+'-motifs.npz'));pred.update({k:aux[k] for k in aux.files});checks+=table(o/(task+'-motifs.tsv'))
  gc=np.array([int(r['GC']) for r in labels]);cp=np.array([int(r['CpG']) for r in labels]);delta=abs(gc[::2]-gc[1::2]);dcp=abs(cp[::2]-cp[1::2])
  assert max(delta)<=5 and np.all(group[::2]==group[1::2])
  conditions['CpGwithin1']=np.repeat(dcp<=1,2)
  conditions['GC2_CpG1']=np.repeat((delta<=2)&(dcp<=1),2)
  quality.append([task,len(y)//2,float(delta.mean()),float(dcp.mean()),int((dcp==0).sum())])
  if task=='denseTF':
   non=np.array([r['id'] not in ctcf for r in labels]).reshape(-1,2).all(1)
   conditions['bothNoCTCF']=np.repeat(non,2)
   richness=aux['profiles'];conditions['sameMotifCount']=np.repeat(richness[::2]==richness[1::2],2)
   features=np.array([int(r['factors']) for r in labels])
   assert min(features[::2])>=8 and max(features[1::2])<=1
  for c in set(group):assert folds(152)['chr'+str(c)]==0
 for r in checks:
  key=r['method'];s=pred[key].astype(float)
  assert np.allclose(stats(y,s),[float(r['AP']),float(r['AUROC'])],atol=1e-9,rtol=0)
  overview.append([task,key,int(key==sel),len(y)//2,r['AP'],r['AUROC'],pairwin(s)])
  if task in human:
   for c in sorted(set(group)):
    m=group==c;bychr.append([task,key,'chr'+str(c),int(m.sum()/2),*stats(y[m],s[m])])
  if key not in [sel,'GC_CpG','wordsAndMotifs','motifMax','profiles','maxProfiles32','cluster','DNAFT','echo28FT','DNAGraph','echo28Graph','GG1echo28','core6mer']:continue
  for condition,mask in conditions.items():
   if mask.sum()<20:continue
   sensitivity.append([task,key,condition,mask.sum()//2,*stats(y[mask],s[mask]),pairwin(s[mask])])
save(o/'models.tsv','task method validationWinner pairs AP AUROC pairWin',overview)
save(o/'sensitivity.tsv','task method condition pairs AP AUROC pairWin',sensitivity)
save(o/'matchQC.tsv','task pairs meanAbsGCdiff meanAbsCpGdiff identicalCpGpairs',quality)
save(o/'byChromosome.tsv','task method chrom pairs AP AUROC',bychr)
for tag in ['PLS','dELS','pELS','CTCF-only']:
 z=np.load(o/(tag+'-scan.npz'))
 for row in table(o/'scan.tsv'):
  if row['task']==tag:assert np.allclose(stats(z['y'],z[row['method']]),[float(row['AP']),float(row['AUROC'])])
# Dyad control. A random displacement independent of location destroys phase locking.
z=np.load(o/'yeast.npz');rng=np.random.default_rng(20261220)
curves=[]
for key in ['phase','magnitude','WWtemplate']:
 m=np.stack([z[key+str(i)] for i in range(-25,26)],axis=1)
 for j in range(1,26):
  wins=(np.sign(m[:,25]-m[:,25-j])+np.sign(m[:,25]-m[:,25+j]))*.25+.5
  ids=rng.integers(0,51,len(m));sign=rng.choice([-1,1],len(m))
  null=.5+.5*np.sign(m[np.arange(len(m)),ids]-m[np.arange(len(m)),(ids+sign*j)%51])
  perchr=[wins[z['chrom']==i].mean() for i in sorted(set(z['chrom']))]
  curves.append([key,j,wins.mean(),null.mean(),*perchr])
save(o/'dyadCheck.tsv','model offset win randomCenter XIII XIV XV XVI',curves)
print('Checked',len(overview),'task/model combinations and scan results.')
