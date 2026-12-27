"""Edit the three Sound recordings with equalization and stereo width from the scan."""
from pathlib import Path
import wave, sys
import numpy as np
from scipy.signal import resample_poly, butter, sosfiltfilt
from scipy.ndimage import gaussian_filter1d

fast='--velocity' in sys.argv
work=Path(__file__).resolve().parents[3]/'local-data/videos'/('velocity' if fast else 'fields')/'work'
seconds,fps=(48,60) if fast else (24,44)
rate=48000
frames=rate*seconds
time=np.arange(frames)/rate
takes=[('Triplet','0d9c6aafa9ae',115,0),('Phase','6649f0ec8068',136,1.07),('Bloom','c1bef59f1bf3',119,.48)]
if fast:
    takes=[('Triplet','2dce8a3b1ecd',100,0),('Phase','19a3b86db6c9',100,0),('Bloom','d5b1fd04c73c',100,0)]
def save(name,pcm):
    with wave.open(str(work/(name+'.wav')),'wb') as out:
        out.setparams((2,2,rate,0,'NONE','none'))
        out.writeframes(pcm.tobytes())
def filter_band(src,cutoff):
    return sosfiltfilt(butter(3,cutoff,fs=rate,output='sos'),src,axis=0)
def edit(name,suffix,speed,crop):
    with wave.open(str(work/(f'music-{seconds}s-'+suffix+'.wav')),'rb') as f:
        assert f.getparams()[:4]==(2,2,rate,frames)
        raw=np.frombuffer(f.readframes(frames),'<i2').astype(float).reshape(-1,2)/32768
    src=resample_poly(raw[round(crop*rate):],speed,100,axis=0)[:frames]
    if fast and name=='Phase':
        # Repeat two bars of the recording to put the closing hit near 47 s.
        # The two sides of this 80 ms crossfade correlate at 0.918.
        cut,lag,n=1919715,132410,3840
        blend=(.5-.5*np.cos(np.linspace(0,np.pi,n)))[:,None]
        src[cut:cut+n]+=blend*(src[cut-lag:cut-lag+n]-src[cut:cut+n])
        src[cut+n:]=src[cut+n-lag:-lag].copy()
    data=np.fromfile(work/name/'windows.bin',dtype='<f4').reshape(seconds*fps,1032)
    t=np.arange(len(data))/fps
    def follow(v):return np.interp(time,t,gaussian_filter1d(v,1.15 if fast else 1.6))[:,None]
    power=data[:,1]
    phase=data[:,2]/.006 if name=='Phase' else power-.5
    # EQ balance follows the relative measured contributions. Phase uses the
    # frequencies of TT, TA, AT, AA. Stereo spread follows the signed score.
    contribution=data[:,4:8]
    bands=(2,0,3,1) if name!='Phase' else (0,1,2,3)
    levels=np.zeros((len(data),4))
    for j,c in enumerate(bands):
        levels[:,j]=np.clip((contribution[:,c]-.25)*10,-3.4,5.5)+phase*(.9+j*1.9)
    if fast and name!='Phase':
        # Open up the arpeggios at peaks, keep the kick stable through the scan.
        levels+=phase[:,None]*np.array([-.90,.8,2.4,4.8])
    width=.91+.38*phase
    np.savetxt(work/name/'mix.csv',np.c_[t,levels,width],delimiter=',',header='seconds,low_db,lower_mid_db,upper_mid_db,high_db,width',comments='')
    attack,tail=(.014,.58) if fast else (.32,1.46)
    src*=np.minimum(1,time/attack)[:,None]*np.minimum(1,(seconds-time)/tail)[:,None]
    low,mid,high=(filter_band(src,f) for f in (145,560,2250))
    out=sum(band*10**(follow(levels[:,j])/20) for j,band in enumerate((low,mid-low,high-mid,src-high)))
    mono=out.mean(axis=1,keepdims=True)
    out=mono+(out-mono)*follow(width)
    # Tame the bass accent at the tail of the first recording.
    if fast:
        # Match levels across cuts and leave headroom for the AAC encode.
        out*=.14/np.sqrt(np.mean(out**2))
        out=.83*np.tanh(out/.83)
    elif name=='Triplet':
        level=np.sqrt(np.mean(out.reshape(240,4800,2)**2,axis=(1,2)))
        gain=gaussian_filter1d(np.minimum(1,.092/np.maximum(.001,level)),1.2)
        out*=np.interp(time,np.arange(240)*.1+.05,gain)[:,None]
        # Smoothly round only the most prominent plucked transients.
        out=.43*np.tanh(out/.43)
    out*=min(.81/np.max(abs(out)),(.135 if fast else .117)/np.sqrt(np.mean(out**2)))
    pcm=np.rint(out*32767).astype('<i2')
    save(name,pcm)
    print(name,'peak',round(np.max(abs(out)),3),'rms dBFS',round(10*np.log10(np.mean(out**2)),2))
    return pcm
save('Velocity' if fast else 'Fields',np.concatenate([edit(*t) for t in takes]))
