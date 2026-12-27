"""Compare the decoded audio clock to the mix at several times in every film."""
import wave, sys
from pathlib import Path
import numpy as np
from scipy.signal import correlate
album='Velocity' if '--velocity' in sys.argv else 'Fields'
work=Path(__file__).resolve().parents[3]/'local-data/videos'/album.lower()/'work'
for label in ('Triplet','Phase','Bloom',album):
    with wave.open(str(work/(label+'.wav'))) as src:
        length=src.getnframes()
        raw=np.frombuffer(src.readframes(length),'<i2').reshape(-1,2)
    decoded=np.fromfile(work/(label+'-decoded.pcm'),'<i2').reshape(-1,2)
    assert len(decoded)==length and np.max(abs(decoded.astype(int)))<32767
    offsets=[]
    for j in range(3,length//48000,8):
        a=raw[j*48000:(j+1)*48000,0].astype(float)
        b=decoded[j*48000:(j+1)*48000,0].astype(float)
        offsets.append(int(np.argmax(correlate(b,a))-(len(a)-1)))
    print(label, 'sample delays',offsets,'decoded peak',np.max(abs(decoded.astype(int))))
    assert max(map(abs,offsets))<=1
    if label==album:
        with wave.open(str(work/'listen.wav'),'wb') as out:
            out.setparams((2,2,48000,0,'NONE','none'))
            out.writeframes(decoded.tobytes())
