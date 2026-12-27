"""Sequence similarity check against all prior human pilot intervals, using only local files."""
from common import *
from human import seq,H
import tempfile,subprocess
def screen(queries):
    with tempfile.TemporaryDirectory() as tmp:
        ref=Path(tmp)/'pilot.fa';query=Path(tmp)/'panel.fa'
        ranges=json.load(open('local-data/fourier/manifest.json'))['regions']
        ref.write_text(''.join('>'+r['chr']+'\n'+seq(r['chr'],r['start'],r['end'])+'\n' for r in ranges))
        query.write_text(''.join('>'+str(i)+'\n'+q+'\n' for i,q in enumerate(queries)))
        result=subprocess.check_output(['minimap2','-t','1','-x','asm20','-k','9','-w','5','-s','40','-m','30','-c',str(ref),str(query)],text=True)
        matches={}
        for line in result.splitlines():
            t=line.split('\t')
            if int(t[9])>=.8*int(t[10]) and int(t[3])-int(t[2])>=.8*int(t[1]):matches[t[0]]=t[5]
        return matches
if __name__=='__main__':
    matches=screen([r['query'] for r in tab(H/'panel.tsv')])
    put(H/'pilot_similarity.tsv','id pilot',sorted(matches.items()))
    print('pilot homology',len(matches))
