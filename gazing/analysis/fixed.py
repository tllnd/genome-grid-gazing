"""Reproduce the fixed-graph rankings in Figure 2 from DNA, then join the RNA evidence ledger."""
from pathlib import Path
import argparse
import csv
import subprocess

from check import read, top100
from fetch import ROOT, fetch


def match(calls, candidates):
    used = {}
    for row in calls:
        z = (int(row['start'])+int(row['end']))//2
        choices = []
        for target in candidates:
            if target['record'] != row['id'] or target['key'] in used:
                continue
            a,b = int(target['start0']),int(target['end0'])
            distance = max(0,a-z,z-b+1)
            if distance <= 128:
                choices.append((distance,abs(a+b-1-2*z),target['key']))
        if choices:
            used[min(choices)[2]] = int(row['rank'])
    return used


def run(path, tag, reuse):
    study = {'E':'epistylis', 'C':'campanella'}[tag]
    with (ROOT/'references/example-inputs.tsv').open() as f:
        item, = [r for r in csv.DictReader(f,delimiter='\t') if r['study']==study and r['name'].endswith(('.fa','.fasta'))]
    fetch(item,path,True)
    out = path/tag
    if not reuse:
        subprocess.run(['node',ROOT/'studies/holdout/score.mjs',tag,path/item['name'],out,'--fixed-only'],check=True)
    with (out/'ranks.tsv').open() as f:
        ranks = list(csv.DictReader(f, delimiter='\t'))
    recorded = read(f'fixed-{tag}.tsv')
    assert len(ranks) == len(recorded) == 300
    for a,b in zip(ranks,recorded):
        assert all(a[k]==b[k] for k in ('method','rank','id','start','end'))
    targets = [r for r in read('ciliate-loci.tsv') if r['key'].startswith(tag+'-')]
    results = {}
    for key,field in [('dna_graph_22','DNA_graph_rank'),('feedback75_graph22','echo_rank'),('identity_22',None)]:
        calls = [r for r in ranks if r['method']==key]
        assert len(calls)==100
        observed = match(calls, targets)
        if field:
            expected = {r['key']:int(r[field]) for r in targets if r[field]}
            assert observed==expected,(tag,key,sorted(observed.items() ^ expected.items())[:8])
        if tag=='E' and not field:
            assert observed['E-045']==33
        results[key] = [r for r in targets if r['key'] in observed]
    results['parser'] = top100(targets)
    for name,hits in results.items():
        print(tag, name, 'structural / RNA / raw', len(hits), sum(int(r['RNA_words'])>0 for r in hits),
              sum(int(r['raw_words'])>0 for r in hits))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=ROOT/'work')
    ap.add_argument('--species',choices=['E','C','both'],default='both')
    ap.add_argument('--reuse',action='store_true',help='Use precomputed work/{E,C}/ranks.tsv')
    args = ap.parse_args()
    for tag in ('EC' if args.species=='both' else args.species):
        run(args.inputs,tag,args.reuse)
