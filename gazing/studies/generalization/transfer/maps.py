from base import *
import subprocess
def main():
 verify(d/'protocol.lock')
 o=d/'fit'
 lock(d/'dist.lock',[d/'blind/pairs119.tsv'])
 raw=list(fasta(119))
 (o/'ref.txt').write_text(''.join(f'{name}\t{len(seq)}\n' for name,seq in raw))
 (o/'ref.bin').write_bytes(b''.join(seq for name,seq in raw))
 files=sorted(p for p in (g/'evidence/holdout/119').glob('*.gz') if any(k in p.name for k in ('DMSO','untreated','WGBS')))
 assert len(files)==5
 with (o/'QC.tsv').open('w') as out:
  print('file\tmatched_rows\tmismatches\tdepth_sum',file=out,flush=True)
  for i,path in enumerate(files):
   subprocess.run([build/'cgmap',o/'ref.txt',o/'ref.bin',path,o/f'map{i}.bin'],check=True,stdout=out)
   print('checked',path.name,flush=True)
if __name__=='__main__':main()
