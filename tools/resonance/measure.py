"""Prepare the E-135 flight from the archived complex taps and the actual reference.
No sound synthesis. All indices in this file are zero based unless explicitly displayed.
"""
import sys, array, csv, hashlib, math, statistics, struct, zipfile
from pathlib import Path

root = Path(__file__).resolve().parents[2]
data = root/'local-data'
layered='--signal' in sys.argv
fast=layered or '--velocity' in sys.argv
out = data/('videos/signal/E-135' if layered else 'videos/velocity/E-135' if fast else 'videos/resonance')
work = out/'work'
work.mkdir(parents=True, exist_ok=True)
target = 'tig00002046'
start, n, p, fps, frames = 33936, 256, 22, 44, 40*44
stride=2 if fast else 1
if fast: start, fps, frames = 31920, 60, 48*60
offsets=[i*stride for i in range(frames)]
if layered:
    start-=120
    offsets=[j//6 for j in range(720)]+[i+120 for i in offsets]
    frames=len(offsets)
with (data/'peritrich/old/E.fa').open() as f:
    for h in f:
        x = next(f).strip().upper()
        if h.split()[0] == '>'+target:
            break
    else:
        raise ValueError('Contig not found')
assert len(x)>start+frames*stride+n and set(x[start-11:start+frames*stride+n])<=set('TCAG')
print(target,len(x),hashlib.sha256(x.encode()).hexdigest())
(work/'reference.bin').write_bytes(bytes('TCAGN'.index(b) if b in 'TCAG' else 4 for b in x))
if fast:
    # Overlay the existing E-135 annotation, separately from the graph score.
    with (data/'peritrich/old/E.tsv').open() as f:
        site=next(q for q in csv.DictReader(f,delimiter='\t') if q['id']==target and q['start']=='34475')
    assert site['strand']=='-' and site['family']=='135'
    high=int(site['end'])
    exons=site['exons'].split(',')
    gaps=list(map(int,site['introns'].split(',')))
    assert len(gaps)==34 and len(exons)==33 and sum(map(len,exons))==50
    with (work/'retained.txt').open('w') as dst:
        for j,ex in enumerate(exons):
            high-=gaps[j]
            low=high-len(ex)
            assert x[low:high][::-1].translate(str.maketrans('ACGT','TGCA'))==ex
            print(low,high,file=dst)
            high=low
    assert high-gaps[-1]==34475
taps = array.array('d',(data/'unprompted/75.f64').read_bytes())
assert len(taps)==4*4*12*8
def project(i):
    z=[0.]*8
    for a in range(12):
        j=i-a
        k=(((j%4)*4+'TCAG'.index(x[j]))*12+a)*8
        for b in range(8): z[b]+=taps[k+b]
    return [complex(*z[k:k+2]) for k in range(0,8,2)]
signal = [project(i) for i in range(start,start+frames*stride+n)]
mag = [[abs(t) for t in row] for row in signal]
with (work/'coefficients.bin').open('wb') as f:
    for row in signal:
        for t in row: f.write(struct.pack('<3f',t.real,t.imag,abs(t)))
def graph(i):
    mu=[]; sd=[]; g=[]; num=den=0.
    for c in range(4):
        v=[row[c] for row in mag[i:i+n]]
        m=sum(v)/n
        groups=[v[(j-start-i)%p::p] for j in range(p)]
        mean=[sum(w)/len(w) for w in groups]
        d=sum((a-m)**2 for a in v)
        b=sum(len(w)*(t-m)**2 for t,w in zip(mean,groups))
        err=sum(sum((a-t)**2 for a in w) for t,w in zip(mean,groups))
        assert abs(d-b-err)<1e-10
        num+=b; den+=d
        mu.append(m); sd.append((d/n)**.5); g+=mean
    return [num/den]+mu+sd+g
records=[graph(i) for i in offsets]
slot={x:i for i,x in enumerate(offsets)}
with zipfile.ZipFile(data/'retrospective/data/E-interior.npz') as z:
    def read(name):
        a=z.read(name+'.npy')
        return a[10+int.from_bytes(a[8:10],'little'):]
    names=read('seq'); pos=memoryview(read('start')).cast('q'); val=memoryview(read('echo7522bp')).cast('f')
    key=target.encode('utf-32le'); j=names.index(key)//len(key); diff=[]
    while names[j*len(key):(j+1)*len(key)]==key:
        i=pos[j]-start
        if i in slot: diff.append(abs(records[slot[i]][0]-val[j]))
        j+=1
assert len(diff)==sum((start+i)%128==0 for i in slot) and max(diff)<1.e-7
print('Archive comparisons',len(diff),'max error',max(diff))
scores=[v[0] for v in records]
print('min / avg / max',min(scores),statistics.mean(scores),max(scores),'peak time',scores.index(max(scores))/fps,'start',start+1+offsets[scores.index(max(scores))])
print('scores each second:',[round(x,3) for x in scores[::fps]])
print('mean & sd, max amp',records[0][1:9],max(map(max,mag)))
print('Z: ',[round(max(abs((v[9+j]-v[1+j//22])/v[5+j//22]) for j in range(88)),2) for v in records[::88]])
with (work/'graph.bin').open('wb') as f:
    for v in records:f.write(struct.pack('<97f',*v))
with (out/'E-135.csv').open('w') as f:
    w=csv.writer(f)
    w.writerow(['frame0','seconds','start1','end1','graph22','base_at_start',*[c+'_magnitude_at_start' for c in 'TCAG']])
    for i,v in enumerate(records):
        w.writerow([i,'%.9f'%(i/fps),start+offsets[i]+1,start+offsets[i]+n,'%.10f'%v[0],x[start+offsets[i]],*['%.10f'%k for k in mag[offsets[i]]]])
