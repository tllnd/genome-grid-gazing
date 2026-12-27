"""Recheck events against source bases, previous measurements and decoded samples."""
from pathlib import Path
import csv, runpy, sys, wave
import numpy as np
from scipy.signal import correlate

folder=Path(__file__).resolve().parent
data=folder.parents[2]/'local-data'
base=data/'videos/signal'
titles=['E-135','Triplet','Phase','Bloom']
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def confirm():
    model=runpy.run_path(str(folder.parent/'fields/scan.py'))
    letters='TCAG'
    keys=dict(A=('C4',261.63),T=('E4',329.63),G=('G4',392.),C=('A4',440.))
    h,origin,_=model['human']()
    genomes={'chr22':(h,origin),'chrXVI':(model['yeast'](),0)}
    for chrom,cent in model['BLOOMS']:
        genomes[chrom]=(model['alga'](chrom,cent)[0],0)
    with (data/'peritrich/old/E.fa').open() as file:
        for line in file:
            if line.split()[0]=='>tig00002046':
                ref=next(file).strip().upper()
                genomes['tig00002046']=([letters.find(v) for v in ref],0)
                break
    n=0
    for k,title in enumerate(titles):
        d=base if k else base/'E-135'
        notes=read(d/(title+'-notes.csv'))
        frames=read(d/(title+'.csv'))
        old=read(base.parent/'velocity'/('' if k else 'E-135')/(title+'.csv'))
        assert len(old)==2880 and len(frames)==3600
        for prior,current in zip(old,frames[720:]):
            assert all(prior[q]==current[q] or (q in ('seconds','frame0') or
                       (q!='sequence' and abs(float(prior[q])-float(current[q]))<1e-9)) for q in prior),current
        stride=[2,4,1,4][k]
        interval=[22,24,2,24][k]
        ds=[400,200,2400,200][k]
        assert len(notes)==120+48*48000//ds
        for j,e in enumerate(notes):
            sample=4800*j if j<120 else 576000+(j-120)*ds
            assert int(e['sample0'])==sample and int(e['frame0'])==sample//800
            row=frames[sample//800]
            ref,offset=genomes[e['sequence']]
            coord=int(e['position1'])
            expected=(int(row['center1']) if k else int(row['start1'])+128)
            if j>=120:expected+=(j-120)%stride
            assert coord==expected
            idx=ref[coord-offset-1]
            assert 0<=idx<4 and letters[idx]==e['base']
            assert e['sequence']==row.get('sequence','tig00002046')
            if j<60:
                assert not e['note'] and not e['hz']
            else:
                assert (e['note'],float(e['hz']))==keys[e['base']]
                n+=1
            assert int(e['accent'])==int(j>=60 and (j<120 or (j-120)%interval==0))
            if title=='Phase':
                assert abs(float(e['dial_real'])*.006-float(row['phase_score']))<1e-8
        print(title,len(notes)-60,'pitch events checked, all 2880 previous frames agree')
    assert n==30000
    print('Total notes',n)
def audio():
    for title in titles+['Signal']:
        d=base/'E-135/work' if title=='E-135' else base/'work'
        dec='decoded.pcm' if title=='E-135' else title+'-decoded.pcm'
        mix='mix.wav' if title=='E-135' else title+'.wav'
        with wave.open(str(d/mix)) as f:
            pcm=np.frombuffer(f.readframes(f.getnframes()),'<i2').reshape(-1,2)
        arr=np.fromfile(d/dec,'<i2').reshape(-1,2)
        assert arr.shape==pcm.shape and np.abs(arr.astype(int)).max()<32767
        offsets=[]
        for j in range(1,len(arr)//48000,4):
            ix=slice(j*48000,(j+1)*48000)
            x=pcm[ix,0].astype(float);y=arr[ix,0].astype(float)
            offsets.append(int(np.argmax(correlate(x,y))-(len(x)-1)))
        assert max(map(abs,offsets))<=1
        print(title,'decoded seconds',len(arr)//48000,'maximum sample delay',max(map(abs,offsets)))
        if title=='Signal':
            with wave.open(str(d/'listen.wav'),'wb') as out:
                out.setparams((2,2,48000,0,'NONE','none'))
                out.writeframes(arr.tobytes())
if __name__=='__main__':
    if '--audio' in sys.argv:audio()
    else:confirm()
