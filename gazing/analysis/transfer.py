"""Scan Z7 with the frozen models or reproduce the selected fit from the E assembly.
No original cache, annotation files or precomputed fungal scores required.
"""
import argparse
import csv
import ctypes as ct
import gzip
import json
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from fetch import ROOT,fetch

P=np.arange(2,129)
MODELS=json.loads((ROOT/'model/models.json').read_text())
BASES=np.full(256,4,np.uint8)
for i,b in enumerate(b'TCAG'):
    BASES[b]=i


def rows(path):
    with path.open() as fh:
        return list(csv.DictReader(fh,delimiter='\t'))


def reference(key,path):
    wanted={r['contig']:int(r['bases']) for r in rows(ROOT/'references'/f'folds-{key}.tsv')}
    with (gzip.open if path.suffix=='.gz' else open)(path,'rb') as fh:
        for s in fh.read().split(b'>')[1:]:
            header,sequence=s.split(b'\n',1)
            name=header.split()[0].decode()
            if name in wanted:
                x=BASES[np.frombuffer(b''.join(sequence.split()).upper(),np.uint8)]
                assert len(x)==wanted.pop(name)
                yield name,x
    assert not wanted


def build(folder):
    dest=Path(folder)/'scan.so'
    source=ROOT/'studies/generalization/transfer/scan.cpp'
    subprocess.run(['clang++','-std=c++17','-shared','-fPIC','-O3','-ffp-contract=off',str(source),'-o',str(dest)],check=True)
    lib=ct.CDLL(str(dest))
    A=np.ctypeslib.ndpointer(flags='C_CONTIGUOUS')
    lib.sound.argtypes=[A,ct.c_int,ct.c_int,A,A]
    lib.project.argtypes=[A,ct.c_int,ct.c_int,ct.c_int,A]
    lib.project.restype=lib.sound.restype=None
    return lib


def windows(lib,key,path,mode):
    kernel=None if mode=='DNA' else np.asarray(MODELS['kernels'][mode],dtype=np.float64)
    for name,x in reference(key,path):
        for a in range(0,len(x)-511,128*2048):
            starts=np.arange(a,min(a+128*2048,len(x)-511),128)
            indices=starts[:,None]+np.arange(512)
            valid=x[indices].max(axis=1)<4
            if not valid.any():
                continue
            indices=indices[valid]
            left=max(a-11,0)
            chunk=x[left:indices[-1,-1]+1]
            if kernel is None:
                data=np.eye(5,dtype=np.float64)[chunk,:4]
            else:
                data=np.empty((len(chunk),4),dtype='float64')
                lib.sound(chunk,len(chunk),left,kernel,data)
            blocks=np.ascontiguousarray(data[indices-left])
            raw=np.empty((len(blocks),127),dtype='float32')
            lib.project(blocks,512,len(blocks),128,raw)
            yield name,starts[valid],(raw.astype(float)*511-(P-1))/np.sqrt(P-1)


def refit(lib,folder):
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import LogisticRegression
    folds={r['contig']:int(r['fold']) for r in rows(ROOT/'references/folds-1.tsv')}
    intervals={}
    for row in rows(ROOT/'results/ciliate-loci.tsv'):
        if row['key'].startswith('E-'):
            intervals.setdefault(row['record'],[]).append((int(row['start0']),int(row['end0'])))
    xs,ys=[],[]
    for name,starts,X in windows(lib,1,folder/'Epistylis_hentscheli_genome.fasta','echo28'):
        if folds[name]<2:
            continue
        y=np.zeros(len(starts),dtype=bool)
        for a,b in intervals.get(name,[]):
            y|=(starts+256>=a)&(starts+256<b)
        xs.append(X)
        ys.append(y)
    X,y=np.vstack(xs),np.concatenate(ys)
    assert (len(y),y.sum())==(208153,1051)
    std=StandardScaler().fit(X)
    clf=LogisticRegression(alpha=1000,class_weight='balanced',max_iter=350,tol=1e-5).fit(std.transform(X),y)
    m=MODELS['models']['echo28']
    for x,b in [(std.mean_,m['mean']),(std.scale_,m['scale']),(clf.coef_[0],m['weights']),(clf.intercept_[0],m['intercept'])]:
        np.testing.assert_allclose(x,b,atol=2e-4,rtol=1e-4)
    print('Verified the 127-feature fit against the frozen model.')


def scan(lib,folder,mode):
    model=MODELS['models'][mode]
    n=0
    peak=(-np.inf,None,None)
    locus=-np.inf
    scores=[]
    for name,starts,X in windows(lib,92,folder/'GCA_014751505.1_ASM1475150v1_genomic.fna.gz',mode):
        pred=((X-model['mean'])/model['scale'])@model['weights']+model['intercept']
        i=pred.argmax()
        if pred[i]>peak[0]:
            peak=(pred[i],name,int(starts[i]))
        if name=='CP061886.1':
            inside=(starts+256>=17723)&(starts+256<19086)
            if inside.any():locus=max(locus,pred[inside].max())
        scores.append(pred)
        n+=len(pred)
    rank=1+int((np.concatenate(scores)>locus).sum())
    print(mode,n,peak[1],peak[2],round(float(peak[0]),6),'rank',rank,flush=True)
    assert (n,peak[1],peak[2],rank)==(267774,'CP061886.1',17792,1)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=ROOT/'work')
    ap.add_argument('--refit',action='store_true',help='Also refit the selected 28 percent regression on ciliate training folds.')
    ap.add_argument('--all',action='store_true',help='Also scan without feedback and at 75 percent feedback.')
    args=ap.parse_args()
    for item in rows(ROOT/'references/example-inputs.tsv'):
        if item['study']=='alternaria' or (args.refit and item['name'].endswith('.fasta')):
            fetch(item,args.inputs,True)
    with tempfile.TemporaryDirectory() as tmp:
        lib=build(tmp)
        if args.refit:refit(lib,args.inputs)
        for mode in (['DNA','echo28','dry','echo75'] if args.all else ['DNA','echo28']):
            scan(lib,args.inputs,mode)
