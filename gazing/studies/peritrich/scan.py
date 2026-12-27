"""Run prior C++ implementation on all records able to contain the shortest target."""
from util import *
root=Path(sys.argv[1]).resolve()
codes=bytes("TCAG".index(chr(i)) if chr(i) in 'TCAG' else 4 for i in range(256))
for t in sys.argv[2:]:
    path=ref(root,t)
    out=root/t
    out.mkdir(exist_ok=True)
    n=bp=possible=scoreable=0
    with sp.Popen([root/'scan',root,t],stdin=sp.PIPE,stderr=sp.DEVNULL) as p, sp.Popen([root/'dna',root,t+'D'],stdin=sp.PIPE,stderr=sp.DEVNULL) as q:
        for k,s in records(path):
            n+=1;bp+=len(s)
            if len(s)<193:continue
            possible+=len(s)
            if len(s)>=256:scoreable+=len(s)
            data=f'{k} {len(s)}\n'.encode()+s.translate(codes)
            p.stdin.write(data);q.stdin.write(data)
        for prog in (p,q):
            prog.stdin.close();assert prog.wait()==0
    for prefix,kind in [(t,'echo'),(t+'D','dna')]:
        (root/(prefix+'-targets.tsv')).write_text('id\tstart\tend\tlabel\n')
        sp.run([root/'rank',root,prefix,'100'],check=True)
        (out/(kind+'.tsv')).write_bytes((root/(prefix+'-calls.tsv')).read_bytes())
    layout={'tag':t,'n':n,'bp':bp,'bp193':possible,'bp256':scoreable,'sha256':sha(path),'rank_echo':sha(out/'echo.tsv'),'rank_dna':sha(out/'dna.tsv')}
    (out/'layout.json').write_text(json.dumps(layout,indent=2)+'\n')
    assert sha(root/(t+'D-paths.tsv'))==sha(root/(t+'-paths.tsv'))
    print(t,n,bp,possible,scoreable,len(read(root/(t+'-paths.tsv'))),'raw paths',flush=True)
