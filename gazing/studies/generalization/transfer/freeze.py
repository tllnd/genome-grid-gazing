from base import *
src=Path(__file__).resolve().parent
files=[src/p for p in ['protocol.md','base.py','windows.py','dist.py','bank.mjs','scan.py','scan.cpp','requirements.txt']]+[src.parent/'inputs.sha256']
for gg in ['1','153']:
 folders=d/'dev'/gg
 files+=[folders/'eval.tsv',folders/'validation.tsv',*folders.glob('*.joblib')]
files+=list(build.glob('*.f64'))
lock(d/'protocol.lock',files)
print('protocol lock',sha(d/'protocol.lock'))
