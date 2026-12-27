"""Offline arithmetic audit. No genome, read, model fit or network required."""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results'


def read(filename):
    with (DATA/filename).open() as f:
        return list(csv.DictReader(f, delimiter=',' if filename.endswith('csv') else '\t'))


def top100(calls):
    """Post hoc longest-first parser baseline, separated by at least 1 kb."""
    budget = []
    for r in sorted(calls, key=lambda x: (-int(x['units']), x['record'], int(x['start0']))):
        if all(r['record'] != b['record'] or int(r['start0']) >= int(b['end0'])+1000
               or int(b['start0']) >= int(r['end0'])+1000 for b in budget):
            budget.append(r)
        if len(budget) == 100:
            return budget
    raise ValueError('Not enough separated loci')


def tally(ledger, tag):
    calls = [r for r in ledger if r['key'].startswith(tag+'-')]
    lists = [[r for r in calls if r[key]] for key in ('DNA_graph_rank','echo_rank')] + [top100(calls)]
    return [[sum(int(r[key])>0 for r in rows) for rows in lists] for key in ('RNA_words','raw_words')]


def frames():
    # Expected TGA counts conditional on the two within-array exon multisets.
    # Phase 2 samples two *different* doublet positions, hence the AT correction.
    rows = read('frame-counts.tsv')
    obs, exp = [0]*3, [0.0]*3
    for r in rows:
        n,t,ga,tg,a,end_t,start_a,at,g,*phases = map(int, list(r.values())[1:])
        obs = [x+y for x,y in zip(obs, phases)]
        exp[0] += t*ga/n
        exp[1] += (n-1)*tg*a/n**2
        exp[2] += (end_t*start_a-at)*g/n**2
    assert len({r['family'] for r in rows}) == 469 and sum(int(r['pairs']) for r in rows) == 3439
    assert obs == [5,55,109]
    assert all(math.isclose(a,b,abs_tol=.0001) for a,b in zip(exp,[56.43835,47.04049,95.29382]))
    return obs, exp


def audit():
    ledger = read('ciliate-loci.tsv')
    assert len(set(r['key'] for r in ledger)) == len(ledger) == 1453
    for r in read('ciliate-summary.csv'):
        subset = [x for x in ledger if x['key'].startswith(r['tag']+'-')]
        assert len(subset) == int(r['candidates'])
        assert sum(int(x['RNA_words'])>0 for x in subset) == int(r['RNA_loci'])
    assert tally(ledger,'E') == [[11,45,65],[7,35,49]]
    assert tally(ledger,'C') == [[3,14,63],[0,3,22]]
    calls = [r for r in read('Epistylis-annotation.tsv') if int(r['full_join_distinct_sequences'])>=2]
    assert len(calls) == 34 and sum(int(r['most_exact_in_one_model'])==0 for r in calls)==5
    full = {r['key'] for r in calls}
    for tag,extra,shared in [('E',34,43), ('C',11,13)]:
        cohort = [r for r in ledger if r['key'].startswith(tag+'-')]
        dna, music = [{r['key'] for r in cohort if r[k] and int(r['RNA_words'])}
                      for k in ('DNA_graph_rank', 'echo_rank')]
        parser = {r['key'] for r in top100(cohort) if int(r['RNA_words'])}
        assert dna <= music and len(music - dna) == extra and len(music & parser) == shared
        if tag == 'E':
            assert len((music - dna) & full) == 15
    e = read('e045.tsv')
    assert [[int(r[k]) for k in ['supporting_ids','full_ids','full_sequences']] for r in e] == [[68,15,14],[5,1,1]]
    assert all(len(r['probe_depth_1_to_83'].split(','))==83 for r in e)
    print('Ciliates verified. Frame counts and conditional expectations', frames())
    z = {r['method']:r for r in read('ranks.tsv') if r['gg']=='92'}
    for k in ['fit_DNA','fit_dry','fit_echo28','fit_echo75']:
        assert [int(z[k][x]) for x in ['best_start','raw_rank','all_windows']]==[17792,1,267774]
    assert int(z['echo75Fixed']['raw_rank'])==9777
    assert any(r['run']=='SRR11922315' and int(r['exact_bases'])==63 for r in read('contigs.tsv'))
    print('Z7 rankings and assembled join verified from tables.')


if __name__=='__main__':
    audit()
