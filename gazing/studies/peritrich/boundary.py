"""Small self-contained example for visual and offline checking of E-135."""
from util import *
import gzip
d=Path(sys.argv[1]);out=d/'boundary'
if len(sys.argv)>2:
    out.mkdir(exist_ok=True)
    gff=Path(sys.argv[2])
    assert sha(gff)=='b0b818b294042b80feb0648be46c106bbfa3026d015442a7f1086720a61c2f0e'
    (out/'gene.gff3').write_text('##gff-version 3\n'+''.join(s for s in gff.open() if 'tig00002046g0026351' in s))
    genome={k:s.decode() for k,s in records(d/'old/E.fa')}
    x=genome['tig00002046'][32695:35222]
    (out/'interval.fa').write_text('>tig00002046:32696-35222_forward\n'+x+'\n')
    g='N'.join(genome.values())
    anchor=rev(genome['tig00002046'][34455:34475])
    assert sum(len(re.findall('(?='+p+')',g)) for p in [anchor,rev(anchor)])==1
    with (out/'mate1.fastq').open('w') as f:
        for run in ['SRR38064071','SRR6486645']:
            ids={r['id'] for r in read(d/'bridges.tsv') if r['key']=='E-135' and r['run']==run}
            ids.add({'SRR38064071':'SRR38064071.100369','SRR6486645':'SRR6486645.377980'}[run])
            with gzip.open(d/'inputs'/(run+'.fastq.prefix'),'rt') as stream:
                while ids:
                    name=next(stream).split()[0][1:]
                    s=next(stream).strip();next(stream);q=next(stream).strip()
                    if name in ids:
                        ids.remove(name);f.write(f'@{name}\n{s}\n+\n{q}\n')
rows={r['key']:r for r in csv.DictReader((d/'ciliate-evidence.csv').open())}
r=rows['E-135'];z=rev(next(records(out/'interval.fa'))[1].decode())
assert len(z)==35222-32696+1
ex=r['gap_sequences'].split(',');i=0
for n,k in enumerate(map(int,r['interval_lengths'].split(','))):
    assert z[i:i+2]=='GT' and z[i+k-2:i+k]=='AG'
    i+=k
    if n<len(ex):
        assert z[i:i+len(ex[n])]==ex[n]
        i+=len(ex[n])
assert i==35222-34476+1 and len(ex)==33
a=z[i:i+23];gap=z[i+23:i+42];tail=z[i+42:]
assert gap.startswith('GT') and gap.endswith('AG') and 35222-i-42==34433
utr=next(s.split('\t') for s in (out/'gene.gff3').read_text().splitlines() if '\tfive_prime_UTR\t' in s)
assert utr[3:5]==['34223','34435'] and utr[6]=='-'
raw=(out/'mate1.fastq').read_text().splitlines()
bridge={v['id']:v for v in read(d/'bridges.tsv') if v['key']=='E-135'}
hits=[];whole=[]
for i in range(0,len(raw),4):
    name,s,_,q=raw[i:i+4];name=name[1:]
    if name not in bridge:
        j=r['proposed_join']
        sign='+' if j in s else '-'
        if sign=='-':s,q=rev(s),q[::-1]
        start=s.index(j);stop=start+len(j)
        flank=s[stop:]
        assert len(j)==50 and len(flank)>=5 and a.startswith(flank)
        whole.append((name,sign,len(s),start+1,stop,len(j),len(flank),min(ord(x)-33 for x in q[start:stop]),hashlib.sha256(s.encode()).hexdigest()))
        continue
    b=bridge[name];l=int(b['joined_nt']);n=int(b['second_exon_nt'])
    target=r['proposed_join'][-l:]+a+tail[:n]
    orient='+' if target in s else '-'
    if orient=='-':s,q=rev(s),q[::-1]
    start=s.index(target)
    assert hashlib.sha256(s.encode()).hexdigest()==b['sequence_sha256'] and 34433-n+1>=34223
    hits.append((name,orient,len(s),start+1,l,a,gap,n,34433,34433-n+1,len(target),min(ord(x)-33 for x in q[start:start+len(target)])))
assert len(hits)==len(bridge)==3
write(out/'verified.tsv','read transform read_nt start1_in_oriented_read joined_nt adjacent skipped UTR_nt UTR_first1 UTR_last1 exact_nt minPhred',hits)
for row in hits:print(*row)

assert len(whole)==2 and len({v[-1] for v in whole})==2
write(out/'full-joins.tsv','read transform read_nt start1_in_oriented_read end1 joined_nt adjacent_nt minPhredJoin oriented_sha256',whole)
print(whole)
