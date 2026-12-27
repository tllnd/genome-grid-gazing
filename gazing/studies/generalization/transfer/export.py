"""Prepare portable coefficients and reduced evaluation data from frozen files."""
from windows import *
verify(d/'predictions.lock');verify(d/'protocol.lock');verify(d/'dist.lock')
out=d/'results'
# Portable means, scales, slopes and intercepts. No code execution on loading the exported files.
models={}
for folder in (d/'dev/1',d/'dev/153',d/'fit'):
 for file in sorted(folder.glob('*.joblib')):
  if folder.name=='fit' and file.stem not in {r['model'] for r in table(folder/'validation.tsv')}:continue
  clf=joblib.load(file)
  models[folder.name+'/'+file.stem]={'mean':clf[0].mean_.tolist(),'scale':clf[0].scale_.tolist(),
     'weights':clf[-1].coef_[0].tolist(),'intercept':float(clf[-1].intercept_[0])}
(out/'coefficients.json').write_text(json.dumps(models,sort_keys=True,indent=1)+'\n')
names,meta,scores,lags,learn=features(1)
labels=table(root/'local-data/conjectures/stage01/E/labels.tsv')
ids=locs(names,meta,labels);pos=(ids>=0)&(meta[:,2]>=2)
data=[]
for key,v in lags.items():
 for i in np.flatnonzero(pos):
  data.append([key,names[meta[i,0]],meta[i,1],labels[ids[i]]['family'],v[i]])
save(out/'training_lags.tsv','method contig start family lag',data)
for tag in [92,186]:
 src=d/'blind'/str(tag);z=np.load(src/'pred.npz')
 keys=['meta','selected','fit_DNA']
 if tag==92:keys+=['echo75Fixed','identityAuto','DNAAuto','echo28Auto','echo75Auto','fit_echo75','fit_dry']
 np.savez_compressed(out/f'windows{tag}.npz',**{k:z[k] for k in keys})
fit=d/'fit'
test=np.load(fit/'meta.npy')[:,2]==0
x=np.load(fit/'seq.npy')[test]
np.savez_compressed(out/'assays.npz',EM=np.load(fit/'EM_sealed.npy')[test],
  BS=np.load(fit/'BS_sealed.npy')[test],motif=(x[:,66]==3)|(x[:,65]==3))
print('exported',len(models),'models',int(pos.sum()),'training windows')
