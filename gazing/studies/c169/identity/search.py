from common import *
# Both strands. Small seeds for short local matches. Full gapped alignments,
# loose reporting then separate filters on identity and coverage.
opts='-k9 -w3 -f 0.00002 -n 2 -m 18 -s 36 -p 0 -N 10000 -c --eqx -g 350 -r 120 -A 2 -B 3 -O 5,15 -E 2,1'
for name,p in {**targets(),'Dfam':out/'dfam.fa','controls':out/'organelle_zepp.fa'}.items():
    print(name,flush=True)
    runmap(p,'queries',name,opts)
    if name not in ('C169','Dfam','controls'):
        runmap(p,'flanks',name+'-flanks','-x asm20 -c --eqx -N 10 -p 0.3')
