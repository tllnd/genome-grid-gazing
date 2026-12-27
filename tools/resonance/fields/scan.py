"""The three flights reuse local reference sequences, projected coefficients and test scores."""
from pathlib import Path
import sys, gzip, zipfile, json, struct, hashlib, csv
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
D = ROOT/'local-data'
SIGNAL = '--signal' in sys.argv
FAST = SIGNAL or '--velocity' in sys.argv
LEAD = 720 if SIGNAL else 0
OUT = D/'videos'/('signal' if SIGNAL else 'velocity' if FAST else 'fields')
WORK = OUT/'work'
GEN = D/'generalization'
Y = GEN/'expansion'
WORK.mkdir(exist_ok=True,parents=True)
FPS,SECONDS,STRIDE,HOLD=(60,48,4,3) if FAST else (44,24,1,8)
N=FPS*SECONDS
BLOOMS=[('NW_005178037.1',382347),('NW_005178026.1',994827),
        ('NW_005178031.1',494603),('NW_005178032.1',302475)]
TAPS=np.fromfile(GEN/'transfer-v1/build/28.f64','<f8').reshape(4,4,12,4,2)
TAPS=TAPS[...,0]+1j*TAPS[...,1]
def packed(b):
    return ((np.frombuffer(b,np.uint8)[:,None]>>np.array([6,4,2,0],np.uint8))&3).ravel()
def human():
    info=json.loads((D/'fourier/manifest.json').read_text())
    index=next(i for i,r in enumerate(info['regions']) if r['chr']=='chr22')
    q=info['regions'][index]
    first=q['start']//262144
    with zipfile.ZipFile(D/'hg38-self-host.zip') as f:
        seq=packed(b''.join(f.read(f'data/hg38/blocks/chr22/{first+i}.dna') for i in range(4)))
    assert hashlib.sha256(seq.tobytes()).hexdigest()==q['baseCodesSHA256']
    a,b,gene,name,cds=next(r for r in json.loads((ROOT/'docs/data/hg38/annotations/chr22.json').read_text()) if r[3]=='MYH9')
    assert 36288726 in cds and 36288939 in cds
    return seq,q['start'],index
def yeast():
    with (Y/'data/sacCer2.2bit').open('rb') as f:
        def nums(n):return struct.unpack('<'+'I'*n,f.read(n*4))
        sig,_,n,_=nums(4)
        assert sig==0x1a412743
        for _ in range(n):
            key=f.read(f.read(1)[0]).decode()
            pos=nums(1)[0]
            if key=='chrXVI': break
        assert key=='chrXVI'
        f.seek(pos)
        size,count=nums(2)
        starts=nums(count); lengths=nums(count)
        f.seek(8*nums(1)[0]+4,1)
        seq=packed(f.read((size+3)//4))[:size].copy()
        for a,b in zip(starts,lengths):seq[a:a+b]=4
    return seq
def alga(chrom,center):
    with gzip.open(D/'c169/input/GCF_000258705.1.fa.gz','rb') as f:
        for line in f:
            if line.split()[0]==('>'+chrom).encode():break
        chunks=[]
        for line in f:
            if line.startswith(b'>'):break
            chunks.append(line.strip().upper())
    lookup=np.full(256,4,np.uint8)
    lookup[list(b'TCAG')]=np.arange(4)
    seq=lookup[np.frombuffer(b''.join(chunks),np.uint8)]
    assert any(a<=center<b for a,b in features(chrom))
    return seq,chrom
def magnitudes(seq,idx):
    assert np.all(seq[idx[:,None]-np.arange(12)]<4)
    # Sum the archived complex numbers, preserving the absolute four-base phase.
    return np.abs(sum(TAPS[(idx-k)%4,seq[idx-k],k] for k in range(12)))
def spectrum(seq,centers,w):
    idx=np.arange(centers[0]-w//2,centers[-1]+w//2)
    v=magnitudes(seq,idx)[centers[:,None]-centers[0]+np.arange(w)]
    ft=np.fft.rfft((v-v.mean(axis=1,keepdims=True))*np.hanning(w)[None,:,None],axis=1)
    u=np.abs(ft)**2
    u[:,1:-1]*=2
    u/=u.sum(axis=(1,2),keepdims=True)
    return u,ft,v
def features(chrom):
    if chrom=='chr22':
        cds=next(r[4] for r in json.loads((ROOT/'docs/data/hg38/annotations/chr22.json').read_text()) if r[3]=='MYH9')
        return list(zip(cds[::2],cds[1::2]))
    if chrom=='chrXVI':
        with (Y/'results/dyads.tsv').open() as f:
            return [(int(r['center0']),int(r['center0'])+1) for r in csv.DictReader(f,delimiter='\t') if r['chrom']=='XVI']
    with (D/'c169/tracks.tsv').open() as f:
        return [(int(r['start0']),int(r['end0'])) for r in csv.DictReader(f,delimiter='\t')
                if r['id']==chrom and r['track']=='tandem' and r['label']=='6']

def write(name,seq,origin,centers,value,amount,angle,field,controls,column,extra,other,chrom,offset=0):
    out=WORK/name
    out.mkdir(exist_ok=True)
    wrap=41 if name=="Phase" else 42
    base=(int(centers[0])+origin-14000)//wrap*wrap-origin
    road=seq[base:centers[-1]+15000]
    assert len(road)>27000
    # Align each cut on the same row boundary even with multiple scaffolds.
    road=road[:len(road)//wrap*wrap]
    with (out/'grid.bin').open('ab' if offset else 'wb') as f:
        shift=f.tell()
        road.tofile(f)
    buf=np.zeros((len(centers),1032),'<f4')
    buf[:,0]=centers-base+shift
    buf[:,1]=np.clip(amount,0,1)
    buf[:,2]=value
    buf[:,3]=angle
    buf[:,4:8]=controls
    buf[:,8:8+field.shape[1]]=field
    assert np.isfinite(buf).all()
    with (out/'windows.bin').open('ab' if offset else 'wb') as f:
        buf.tofile(f)
    if FAST:
        first=centers[0]+origin
        with (out/'markers.txt').open('a' if offset else 'w') as f:
            for a,b in features(chrom):
                if b>first and a<=centers[-1]+origin:
                    print(offset,first+1,chrom,a+1,b,file=f)
        with (out/'coords.bin').open('ab' if offset else 'wb') as f:
            (centers+origin+1).astype('<i4').tofile(f)
    with (OUT/f'{name}.csv').open('a' if offset else 'w') as f:
        wr=csv.writer(f)
        if not offset:
            wr.writerow(['frame0','seconds','center1',column,extra,'display_intensity']+(['sequence'] if FAST else []))
        for j in range(len(centers)):
            wr.writerow([offset+j,round((offset+j)/FPS,9),centers[j]+origin+1,'%.10g'%value[j],other[j],round(buf[j,1],7)]+([chrom] if FAST else []))
    j=np.argmax(value)
    print(name,'peak',(j+offset)/FPS,centers[j]+origin+1,value[j],'extra',other[j],'center',value[len(centers)//2])
    print('profile',np.round(buf[::FPS,1],2))
def periodic(name,algal=False,cut=0):
    count=N//4 if FAST and algal else N
    if algal:
        chrom,center=BLOOMS[cut if FAST else -1]
        seq,chrom=alga(chrom,center);origin=0;w=512
    else:
        seq,origin,index=human();center=36288832-origin;w=256;chrom='chr22'
    positions=center+(np.arange(count)-count//2)*STRIDE
    offset=count*cut+(LEAD if cut else 0)
    if SIGNAL and not cut:
        positions=np.r_[positions[0]+np.arange(-LEAD,0)//6,positions]
        count+=LEAD
    u,ft,v=spectrum(seq,positions,w)
    power=u.sum(axis=2)
    if algal:
        peak=4+np.argmax(power[:,4:],axis=1)
        score=power[np.arange(count),peak]
        ref=np.load(D/'retrospective/data/whole-alga.npz')
        keep=(ref['sequence']==chrom)&np.isin(ref['center0'],positions)
        archival=ref['echo28FTmax'][keep]
        current=score[np.searchsorted(positions,ref['center0'][keep])]
        column,extra,other='maximum_power','peak_bin',peak
        amount=(score-.010)/.25
        bands=u[np.arange(count),peak]
    else:
        score=power[:,85]+power[:,86]
        records=(1048576-256)//32+1
        raw=np.memmap(D/'fourier/audio-power.f32le',dtype='<f4',mode='r').reshape(-1,records,129)
        ok=((positions%32)==0)&(np.r_[True,np.diff(positions)>0])
        archival=raw[index,(positions[ok]-128)//32]
        current=power[ok]
        column,extra,other='power_bins_85_86','pilot_audio_third',np.log1p(128*score)
        amount=score/(.132 if FAST else .128)
        bands=u[:,85]+u[:,86]
    err=np.abs(archival-current).max()
    print(name,len(archival),'historic windows, max error',err)
    assert len(archival)>5 and err<1e-7
    # Column-major carrier order in the shader is T, C, A, G.
    field=u[:,1:].reshape(count,-1)
    angle=np.angle(ft[:,85,0]) if not algal else peak.astype(float)
    controls=bands/bands.sum(axis=1,keepdims=True)
    write(name,seq,origin,positions,score,amount,angle,field,controls,column,extra,other,chrom,offset)
def phase():
    seq=yeast()
    origin=121253
    pos=origin+(np.arange(N)-N//2)//HOLD
    if SIGNAL:pos=np.r_[pos[0]+np.arange(-LEAD,0)//6,pos]
    tt=np.r_[np.arange(-72,-30),np.arange(30,72)]
    v=seq[pos[:,None]+tt]
    u=seq[pos[:,None]+tt+1]
    assert max(v.max(),u.max())<4
    ww=((v%2==0)&(u%2==0)).astype(float)
    spec=np.loadtxt(Y/'results/dyadSpectrum.tsv',skiprows=1)
    p,mag,re,im=spec[spec[:,1].argmax()]
    assert abs(p-10.25)<1e-6
    rot=np.exp(2j*np.pi*(tt+.5)/p)*complex(re,-im)
    points=(ww-ww.mean(axis=1,keepdims=True))*rot[None,:]/len(tt)
    z=points.sum(axis=1)
    ref=np.load(Y/'results/yeast.npz')
    ix,=np.where((ref['chrom']==15)&(ref['pos']==121254))
    assert len(ix)==1
    err=max(abs(ref['phase'+str(j)][ix[0]]-z[LEAD+N//2+j*HOLD].real) for j in range(-25,26))
    print('Phase, 51 offsets, max error',err)
    assert err<1e-12
    controls=np.stack([((v==a)&(u==b)).mean(axis=1) for a,b in ((0,0),(0,2),(2,0),(2,2))],axis=1)
    controls/=controls.sum(axis=1,keepdims=True)
    field=np.stack((ww,points.real,points.imag,v),axis=-1).reshape(len(pos),-1)
    write('Phase',seq,0,pos,z.real,abs(z)/.006,np.angle(z),field,controls,'phase_score','phase_rad',np.angle(z),'chrXVI')
if __name__=='__main__':
    periodic('Triplet')
    phase()
    for cut in range(4 if FAST else 1):periodic('Bloom',True,cut)
