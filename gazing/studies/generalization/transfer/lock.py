from base import *
verify(d/'protocol.lock')
verify(d/'dist.lock')
src=Path(__file__).resolve().parent
inputs=[d/'protocol.lock',d/'dist.lock',d/'fit/pred119.npz',d/'fit/validation.tsv',d/'fit/training_contrasts.tsv',d/'fit/meta.npy',d/'fit/seq.npy',d/'fit/EM_sealed.npy',d/'fit/BS_sealed.npy',d/'inputs/logan.sha256']
for tag in ['92','186']:
 inputs.extend([d/f'blind/{tag}/{name}' for name in ('pred.npz','peaks.tsv','seq.json')])
for name in ('methyl.py','maps.py','sites.py','cgmap.cpp','freeze.py','lock.py'):
 inputs.append(src/name)
lock(d/'predictions.lock',inputs)
print('locked',sha(d/'predictions.lock'),flush=True)
