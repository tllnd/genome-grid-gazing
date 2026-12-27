"""Optional local cross-check. CLI access is never needed to score a record."""
import subprocess
from common import *
exe=os.getenv('XIHL','/Applications/Xihl Editor.app/Contents/MacOS/dna-cli')
version=subprocess.check_output([exe,'--version'],text=True).strip()
def stop(seq):
    v=subprocess.run([exe,'translate','--input','-','--start','0','--end',str(len(seq)//3*3),'--strand','forward'],input='>q\n'+seq+'\n',text=True,capture_output=True,check=True)
    aa=json.loads(v.stdout)['result']['amino_acids']
    return next(i for i,z in enumerate(aa) if z['amino_acid']=='*')
rows=[]
keys=tab(root/'H/key.tsv');panel=tab(root/'H/panel.tsv')
for task in ['25','220']:
    for case in ['1','0']:
        k=next(x for x in keys if x['task']==task and x['case']==case)
        s=panel[int(k['id'])]['query']
        rows.append([version,k['id'],len(s)//3-1,stop(s)])
for x in tab(root/'H/isoforms.tsv'):
    rows.append([version,x['version'],int(x['stop_aa']),stop(x['transcript'])])
assert all(r[-1]==r[-2] for r in rows)
put(root/'H/Xihl.tsv','cli id expected observed',rows)
print(rows)
