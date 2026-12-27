"""Apply measurement-controlled EQ and stereo width to a finished Sound recording.
Only the source WAV supplies audio. All four bands sum to the unchanged source at unity.
"""
import math, wave, array, csv, struct, sys
from pathlib import Path
fast='--velocity' in sys.argv
fps,frames,stride=(60,2880,2) if fast else (44,1760,1)
folder=Path(__file__).resolve().parents[2]/'local-data/videos'/('velocity/E-135' if fast else 'resonance')
work=folder/'work'
path=Path(sys.argv[1])
with wave.open(str(path),'rb') as w:
    assert (w.getsampwidth(),w.getnchannels(),w.getframerate(),w.getnframes())==(2,2,48000,48000*frames//fps)
    params=w.getparams()
    samples=array.array('h',w.readframes(w.getnframes()))
rate=48000
n=len(samples)//2
graph=list(struct.iter_unpack('<97f',(work/'graph.bin').read_bytes()))
coeff=list(struct.iter_unpack('<12f',(work/'coefficients.bin').read_bytes()))
assert len(graph)==frames
def settings(i):
    v=graph[i]
    score=v[0]/.32
    levels=[]
    # Low to high, in the order of the four analysis carriers A, T, G, C.
    for band,c in enumerate((2,0,3,1)):
        # A short symmetric average around the middle of the visible 256 bases.
        m=sum(coeff[j][3*c+2] for j in range(i*stride+124,i*stride+132))/8.
        rel=math.tanh((m-v[1+c])/v[5+c]*1.6)
        db=(3.5,4.5,5.0,6.5)[band]*rel + (1.,2.,4.,8.)[band]*(score-.55)
        levels.append(10.**(db/20.))
    return levels+[.68+.63*score]
controls=[settings(i) for i in range(frames)]
with (work/'automation.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow(['frame0','gain_low_A','gain_lowmid_T','gain_highmid_G','gain_high_C','stereo_width'])
    for i,v in enumerate(controls): w.writerow([i,*v])
controls.append(controls[-1])
def lowpass(src,cut):
    # Two passes in opposite directions avoid timing offsets across the bands.
    k=1-math.exp(-2*math.pi*cut/rate)
    l=r=0.
    res=array.array('f',[0.])*(2*n)
    for j in range(0,2*n,2):
        l+=k*(src[j]-l); r+=k*(src[j+1]-r)
        res[j]=l; res[j+1]=r
    for j in range(2*n-2,-1,-2):
        l+=k*(res[j]-l); r+=k*(res[j+1]-r)
        res[j]=l; res[j+1]=r
    return res
lo,mid,hi=[lowpass(samples,hz) for hz in (150,560,2100)]
out=array.array('f',[0.])*(2*n)
for frame,(a,b) in enumerate(zip(controls,controls[1:])):
    left=(frame*rate+fps-1)//fps;right=((frame+1)*rate+fps-1)//fps
    step=[(u-v)/(right-left) for u,v in zip(b,a)]
    for s in range(left,right):
        j=s*2
        g0,g1,g2,g3,width=[v+(s-left)*d for v,d in zip(a,step)]
        l=g0*lo[j]+g1*(mid[j]-lo[j])+g2*(hi[j]-mid[j])+g3*(samples[j]-hi[j])
        j+=1
        r=g0*lo[j]+g1*(mid[j]-lo[j])+g2*(hi[j]-mid[j])+g3*(samples[j]-hi[j])
        side=(l-r)*.5*width
        out[j-1]=(l+r)*.5+side
        out[j]=(l+r)*.5-side
if fast:
    # Fade the held last bar and leave headroom for the brighter graph peaks.
    rms=math.sqrt(sum(x*x for x in out)/len(out))
    for j in range(n):
        scale=min(1,j/720,(n-1-j)/29760)*.145/(.82*rms)
        for idx in (2*j,2*j+1):out[idx]=.82*32767*math.tanh(out[idx]*scale)
    gain=min(1,32767*.794/max(map(abs,out)))
else:
    gain=32767*.794/max(map(abs,out))
pcm=array.array('h',(round(x*gain) for x in out))
with wave.open(str(work/'mix.wav'),'wb') as f:
    f.setparams(params)
    f.writeframes(pcm.tobytes())
print('RMS dBFS',10*math.log10(sum(x*x for x in pcm)/len(pcm)/32768**2),'peak',max(map(abs,pcm)))
