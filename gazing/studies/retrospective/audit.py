"""Check score archives, rebuild automatic maxima and calculate frozen human transfer."""
from panel import *
suffix=['Auto','Graph','FT','Fixed22','FTmax','Position','Bins','DCT','Walsh']
def read(t,key):
 return np.load((o if t in old and not key.startswith('direct') else out)/f'{t}-scores.npz')
def compare():
 allmetrics=[];checks=[];direction=[];gaps=[];target=[];common=[]
 for t in old+new:
  print(t,flush=True)
  ds=np.load((temp if t in old else out)/f'{t}.npz')
  fold=ds['fold'];x=ds['X'];yy=ds['y'];g=ds['group']
  assert np.all(yy[::2]==1) and np.all(yy[1::2]==0) and np.array_equal(g[::2],g[1::2])
  assert not set(g[fold==0])&set(g[fold!=0])
  a=out/f'{t}-metrics.tsv';history=[a] if t in new else [o/a.name,a]
  saved={}
  for path in history:
   params={r['method']:r['C'] for r in table(path.parent/f'{t}-validation.tsv')}
   packet=np.load(path.parent/f'{t}-scores.npz')
   assert np.array_equal(packet['y'],yy[fold==0]) and np.array_equal(packet['testrows'],np.where(fold==0)[0])
   for r in table(path):
    name=r['method'];s=packet[name];y=packet['y'];p,u=stats(y,s)
    assert abs(p-float(r['AP']))<1e-10 and abs(u-float(r['AUROC']))<1e-10 and abs(cm.pairwin(s)-float(r['pairWin']))<1e-10
    if name in saved:np.testing.assert_allclose(s,saved[name],atol=1e-6,rtol=1e-5)
    else:
     saved[name]=s
     allmetrics.append([t,name,len(y)//2,float(r['validationAP']),u,p,cm.pairwin(s),int(round(100*float(r['top100']))),params[name], 'original' if path.parent==o else 'review'])
  sel=fold<=1;te=fold[sel]==0;val=~te;v=x[sel]
  for h,k in reps+extra:
   names=[k+q for q in suffix]
   assert all(z in saved for z in names)
   scores=np.concatenate([graphZ(encode(part,h),128).astype('f').max(1) for part in np.array_split(v,1+len(v)//256)])
   err=np.max(abs(scores[te]-saved[k+'Auto']));assert err<1e-6
   checks.append([t,k,len(names),len(y)//2,err])
   if t=='PLS':
    data=table(o/'PLS.tsv');cc=np.array([[int(r['GC']),int(r['CpG'])] for r in data])[sel]
    for split,idx in [('validation',val),('test',te)]:
     for tag,sub in [('all',np.ones(idx.sum()//2,bool)),('strict',(abs(cc[idx][::2]-cc[idx][1::2])<=[2,1]).all(1))]:
      s=scores[idx][np.repeat(sub,2)];labels=yy[sel][idx][np.repeat(sub,2)]
      direction.append([k,split,tag,len(s)//2,auc(labels,s),cm.pairwin(s),np.median(s[::2]),np.median(s[1::2])])
  for m in ('Auto','FT','Graph'):
   for k in ('dry','echo28','echo75','direct28','direct75'):
    v=saved[k+m];w=saved['DNA'+m];cl=g[fold==0];labels=np.unique(cl)
    diff=[auc(y[cl==i],v[cl==i])-auc(y[cl==i],w[cl==i]) for i in labels]
    gaps.append([t,m,k,auc(y,v)-auc(y,w),len(diff),sum(d>0 for d in diff),min(diff),max(diff)])
  if t=='algaCDS':
   coeff=np.load(out/'humanCDS-coefficients.npz');sample=x[fold==0];values={}
   for h,k in reps+extra:
    cm.signal=encode;f=cm.merge(sample,h,k)
    for key in ('Graph','FT','Bins','Position','Walsh','DCT'):values[k+key]=f[key]
   values['identity']=dna(sample[:,11:],128)[1];values['kmer4']=cm.kmers(sample[:,11:],4)
   fs={}
   for key,V in values.items():
    s=V@coeff[key+'Coef']+coeff[key+'Intercept'];fs[key]=s
    target.append([key,len(s)//2,*stats(y,s),cm.pairwin(s),auc(y,saved[key])])
   np.savez_compressed(out/'frozen-scores.npz',y=y,**fs)
 save(out/'panel.tsv','task method testPairs validationAP AUROC AP pairWin positivesInFirst100 C source',allmetrics)
 save(out/'coverage.tsv','task representation methods testPairs maxAbsAutoError',checks)
 save(out/'promoter-direction.tsv','representation split subset pairs AUROC pairedWin positiveMedian controlMedian',direction)
 save(out/'group-differences.tsv','task model representation deltaAUROC groups groupsImproved minDelta maxDelta',gaps)
 save(out/'frozen.tsv','method pairs AP AUROC pairWin localAUROC',target)
 rows=[]
 for t in old+new:
  lookup={r[1]:r for r in allmetrics if r[0]==t}
  for h,k in reps+extra:
   rows.append([t,k,lookup[k+'Auto'][2],*[f'{lookup[k+q][4]:.6f}' for q in suffix],*[f'{lookup[k+q][5]:.6f}' for q in suffix]])
 save(out/'Model-comparison.tsv','task representation testPairs '+' '.join(m+'_'+q for m in ['AUROC','AP'] for q in suffix),rows)
 print('Passed',len(allmetrics),'unique metrics and',len(checks),'Auto reconstructions')
if __name__=='__main__':compare()
