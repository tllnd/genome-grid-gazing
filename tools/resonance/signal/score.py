"""Two synthetic voices driven by the event coordinates and archived complex measurements."""
import csv, wave, sys, re
from pathlib import Path
import numpy as np
from scipy.signal import butter, sosfilt

root=Path(__file__).resolve().parents[3]
data=root/'local-data'
out=data/'videos/signal'
sr=48000
# Read the project's Gene Arukah assignment in packed-reference order.
mapping=dict((key,(float(hz),note)) for key,hz,note in re.findall(
    r'([ATGC]): \[([\d.]+), "([A-G]4)"\]',(root/'gazing/renderer/score.mjs').read_text()))
letters='TCAG'
hz=np.array([mapping[c][0] for c in letters])
assert [mapping[c][1] for c in letters]==['E4','A4','C4','G4']
titles=['E-135','Triplet','Phase','Bloom']
def save(path,pcm):
    with wave.open(str(path),'wb') as f:
        f.setparams((2,2,sr,0,'NONE','none'))
        f.writeframes(pcm.tobytes())
def rms(x):return np.mean(x*x)**.5

def events(name):
    echo=name=='E-135'
    dest=out/name if echo else out
    work=dest/'work'
    with (dest/(name+'.csv')).open() as f:rows=list(csv.DictReader(f))
    if echo:
        loc=np.array([int(r['start1'])-1+128 for r in rows])
        chrom=np.full(len(rows),'tig00002046')
        dna=np.fromfile(work/'reference.bin','u1')
        pos=loc
        intensity=np.array([float(r['graph22'])/.323 for r in rows])
    else:
        loc=np.array([int(r['center1'])-1 for r in rows])
        chrom=np.array([r['sequence'] for r in rows])
        dna=np.fromfile(work/name/'grid.bin','u1')
        win=np.fromfile(work/name/'windows.bin','<f4').reshape(3600,1032)
        pos=win[:,0].astype(int)
        intensity=win[:,1].astype(float)
    # Keep every intervening reference base, including those traversed between frames.
    stride={'E-135':2,'Phase':1,'Triplet':4,'Bloom':4}[name]
    idx=np.arange(3600)
    starts=np.r_[idx[:720:6],idx[720::3 if name=='Phase' else 1]]
    counts=np.where(starts<720,1,stride)
    frame=np.repeat(starts,counts)
    sub=np.arange(len(frame))-np.repeat(np.cumsum(counts)-counts,counts)
    x=loc[frame]+sub
    addr=pos[frame]+sub
    sample=frame*800+sub*(800//stride)
    section=chrom[frame]
    code=dna[addr]
    assert (code<4).all() and ((np.diff(x)==1)|(section[1:]!=section[:-1])).all()
    assert (sample[60]==6*sr and sample[120]==12*sr and (np.diff(sample)>0).all())
    if name=='Phase':
        # Magnitude and angle from the 10.25 bp yeast dial, with no echo model.
        z=(win[frame,1].astype(float)*np.exp(1j*win[frame,3].astype(float)))[:,None]
    else:
        bank=data/('unprompted/75.f64' if echo else 'generalization/transfer-v1/build/28.f64')
        taps=np.fromfile(bank,'<f8').reshape(4,4,12,4,2)
        taps=taps[...,0]+1j*taps[...,1]
        z=sum(taps[(x-j)%4,dna[addr-j],j] for j in range(12))
        if echo:
            ref=np.fromfile(work/'coefficients.bin','<f4').reshape(-1,4,3)[addr-31800]
            assert np.max(np.abs(z-(ref[...,0]+1j*ref[...,1])))<1e-7
    spacing={'E-135':22,'Triplet':24,'Bloom':24,'Phase':2}[name]
    # Longer envelopes at fixed reference intervals leave all other attacks in the mix.
    accent=(sample>=sr*6)&((sample<sr*12)|(((np.arange(len(code))-120)%spacing)==0))
    with (dest/(name+'-notes.csv')).open('w') as f:
        wr=csv.writer(f)
        wr.writerow(['sample0','seconds','frame0','sequence','position1','base','note','hz','accent','graph_intensity']+
                    [c+'_'+q for c in (['dial'] if name=='Phase' else letters) for q in ['real','imag']])
        for j,s in enumerate(sample):
            b=letters[code[j]]
            wr.writerow([s,round(s/sr,9),frame[j],section[j],x[j]+1,b,
                        mapping[b][1] if j>=60 else '',mapping[b][0] if j>=60 else '',
                        int(accent[j]),intensity[frame[j]],*z[j].view('f8')])
    return work,code,z,sample,intensity[frame],section,accent

def render(name):
    work,code,z,samples,level,sections,accent=events(name)
    # Render each scaffold separately. No echo or synthesis crosses a sequence cut.
    split=np.r_[0,np.flatnonzero(sections[1:]!=sections[:-1])+1,len(code)]
    layers=[]
    for lo,hi in zip(split[:-1],split[1:]):
        data_z=z[lo:hi]
        start=samples[lo]
        n=(samples[hi] if hi<len(code) else sr*60)-start
        at=samples[lo:hi]-start
        seconds=np.arange(n)/sr
        def interp(v):return np.interp(np.arange(n),at,v)
        power=interp(level[lo:hi])
        bass=np.zeros((n,2)); top=np.zeros_like(bass)
        for c in range(data_z.shape[1]):
            a=data_z[:,c]
            freq=(hz[2] if name=='Phase' else hz[c])/4
            # Phase steers the low voice and its stereo image. Energy opens harmonics.
            mag=np.abs(a)
            mag=mag/max(.00001,np.percentile(mag,95))
            phase=np.angle(a)
            mod=interp(np.cos(phase))
            pan=interp(np.sin(phase))
            env=interp(np.tanh(mag*1.15))
            if name!='Phase':
                mod=interp(np.cos(phase)*np.tanh(mag))
                pan=interp(np.sin(phase)*np.tanh(mag))
            # Smooth the controls in sample time, independent of picture cadence.
            mod,pan,env=sosfilt(butter(2,36,fs=sr,output='sos'),np.array([mod,pan,env]),axis=1)
            theta=2*np.pi*freq*seconds+.53*mod
            edge=.36+.53*power+.17*env
            body=np.sin(theta)+edge*(.73*np.sin(2*theta)+.39*np.sin(3*theta)+.23*np.sin(5*theta))
            tone=body*(.16+env)*(.71+.62*power)
            bass[:,0]+=tone*(1-.51*pan)
            bass[:,1]+=tone*(1+.51*pan)
        # Each base opens its assigned oscillator for a short, overlapping pluck.
        for c in range(4):
            ii=np.flatnonzero((code[lo:hi]==c)&(samples[lo:hi]>=sr*6))
            if not len(ii):continue
            env=np.zeros(n); bright=np.zeros(n)
            for main in (False,True):
                ids=ii[accent[lo+ii]==main]
                if not len(ids):continue
                dt=.1 if main else (samples[121]-samples[120])/sr
                decay=.079 if main else max(.013,.51*dt)
                u=np.arange(round(sr*decay*6))/sr
                hit=(1-np.exp(-u/min(.002,dt*.13)))*np.exp(-u/decay)
                if not main:hit*=.31 if name=="Phase" else .115
                attack=hit*np.exp(-u/(decay*.58))
                for j in ids:
                    s=at[j]; m=min(len(u),n-s)
                    env[s:s+m]+=hit[:m]
                    bright[s:s+m]+=attack[:m]
            theta=2*np.pi*hz[c]*seconds
            tone=env*(np.sin(theta)+.4*np.sin(2*theta)+.12*np.sin(4*theta))
            tone+=bright*(.88+1.42*power)*(.49*np.sin(3*theta)+.32*np.sin(4*theta)+.20*np.sin(6*theta))
            pan=(-.26,.39,-.38,.18)[c]
            top[:,0]+=tone*(1-pan)
            top[:,1]+=tone*(1+pan)
        top*= (.74+.79*power[:,None])
        # Stereo reflections of the same attacks, with no additional notes.
        delay=round(sr*.15)
        for m in (1,2,3):
            top[delay*m:]+=(.26**m)*top[:-delay*m,::-1]
        # Envelope of the accented DNA gates also shapes the existing low voice.
        gates=np.zeros(n)
        for a in at[accent[lo:hi]]:
            u=np.arange(min(n-a,7200))/sr
            gates[a:a+len(u)]+=(1-np.exp(-u/.003))*np.exp(-u/.043)
        bass*=1-.47*gates[:,None]
        # Preserve the rhythmic contrast as the scan speeds up.
        for part in (bass,top):
            gains=[]
            for a,b in ((0,min(12*sr,n)),(min(12*sr,n),n)) if start==0 else ((0,n),):
                if b>a:
                    reg=part[a:b]
                    amp=rms(reg[6*sr:] if a==0 and start==0 and part is top else reg)
                    gains.append(1/max(.0001,amp))
            if len(gains)==1:part*=gains[0]
            else:part*=np.interp(seconds,[11.985,12.015],gains)[:,None]
        # The label shows the actual isolated layer over the next 40 ms.
        if start==0:
            osc=np.concatenate([bass[:6*sr],top[6*sr:16*sr]]).mean(axis=1)
            trace=osc[np.arange(900)[:,None]*800+np.arange(0,1920,8)]
            np.tanh(trace*.55).astype('<f4').tofile(work/(name+'-trace.bin'))
        fade=np.minimum(1,seconds/(.075 if not start else .004))*np.minimum(1,(n/sr-seconds)/(.48 if hi==len(code) else .004))
        layers.append((bass*.106+top*.114)*fade[:,None])
    mix=np.concatenate(layers)
    pcm=np.round(32767*.79*np.tanh(mix/.79)).astype('<i2')
    assert pcm.shape==(60*sr,2)
    save(work/('mix.wav' if name=='E-135' else name+'.wav'),pcm)
    print(name,'events',len(code),'notes',len(code)-60,'rms',round(20*np.log10(rms(pcm.astype(float)/32768)),2),'peak',np.abs(pcm).max(),flush=True)

if __name__=='__main__':
    if '--join' not in sys.argv:
        for title in sys.argv[1:] or titles:render(title)
    if len(sys.argv)==1 or '--join' in sys.argv:
        pieces=[]
        for title in titles:
            path=out/('E-135/work/mix.wav' if title=='E-135' else 'work/'+title+'.wav')
            with wave.open(str(path)) as f:
                assert f.getparams()[:4]==(2,2,sr,sr*60)
                pieces.append(np.frombuffer(f.readframes(sr*60),'<i2'))
        save(out/'work/Signal.wav',np.concatenate(pieces))
