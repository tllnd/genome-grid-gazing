"""Post-hoc GG92 transfer diagnostic. Read frozen local inputs, leave original run alone.

From the dna-matrix root, use local-data/generalization/transfer-v1/build/venv/bin/python
gazing/studies/diagnostics/spacing68.py (one command). Requires the two rows.f32 caches.
The comparison is descriptive and uses overlapping windows in one fungal locus.
"""
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

OUT = Path(__file__).resolve().parent
DATA = OUT.parents[2] / 'local-data'
D = DATA / 'generalization/transfer-v1'
R = D / 'results'
LAGS = np.arange(2, 129)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def load_rows(subdir):
    # Match transfer/windows.py. Graph 2 is the 28% echo after DNA and dry.
    directory = D / subdir
    names = json.loads((directory / 'seq.json').read_text())
    raw = np.memmap(directory / 'rows.f32', dtype='<f4', mode='r').reshape(-1, 670)
    q = np.asarray(raw[:, 410:537], dtype=float)
    return names, raw[:, :3].astype(int), (511*q - (LAGS-1)) / np.sqrt(LAGS-1)


def three_steps(row):
    # From the beginning of an intron to the beginning of the next, in transcript order.
    steps = [int(n)+len(e) for n,e in zip(row['introns'].split(','),row['exons'].split(','))]
    assert len(steps) == int(row['units'])-1
    return [sum(steps[j:j+3]) for j in range(len(steps)-2)]


def write(name, rows):
    with (OUT/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    names, meta, X = load_rows('dev/1')
    train = meta[:, 2] >= 2
    meta, X = meta[train], X[train]
    labels = read(DATA/'conjectures/stage01/E/labels.tsv')
    ids = np.full(len(X), -1)
    for i, row in enumerate(labels):
        if row['id'] not in names:
            continue
        sid = names.index(row['id'])
        a, b = np.searchsorted(meta[:,0], [sid,sid+1])
        lo, hi = np.searchsorted(meta[a:b,1]+256, [int(row['start']),int(row['end'])])
        ids[a+lo:a+hi] = i
    y = ids >= 0
    counts = Counter(ids[y])
    triple = {i:three_steps(labels[i]) for i in counts}
    spans = Counter(s for values in triple.values() for s in values)
    flagged = sorted(i for i, values in triple.items() if 68 in values)
    flag = np.isin(ids, flagged)
    peak68 = (X.argmax(1)+2 == 68) & y
    assert (len(X), y.sum(), len(counts), len(flagged), flag.sum(), peak68.sum()) == (208153,1051,200,58,276,2)
    print('Three-step spans', sum(spans.values()), spans.most_common())
    print('Peak 68 windows', peak68.sum(), 'overlap with flagged', (peak68 & flag).sum())

    names, fm, F = load_rows('blind/92')
    [hit] = [r for r in read(R/'parser92.tsv') if r['definition']=='primary']
    target = ((fm[:,0]==names.index(hit['contig'])) & (fm[:,1]+256>=int(hit['start'])) &
              (fm[:,1]+256<int(hit['end'])))
    assert len(F)==267774 and target.sum()==11

    def rank(scores):
        return int(1+np.count_nonzero(scores > scores[target].max()))

    orig = json.loads((R/'coefficients.json').read_text())['1/echo28']
    w = np.asarray(orig['weights'])
    z = (F-orig['mean']) / orig['scale']
    original = z@w + orig['intercept']
    assert np.allclose(original, np.load(D/'blind/92/pred.npz')['selected'], atol=1e-8, rtol=0)
    best = original.argmax()
    assert target[best] and fm[best,1] == 17792
    print('Frozen rank', rank(original), 'zero 68', rank(original-z[:,66]*w[66]),
          'zero 22+43', rank(original-z[:,[20,41]]@w[[20,41]]))
    print('Training positive mean z at 68', ((X[y,66]-orig['mean'][66])/orig['scale'][66]).mean())
    print('Max training positive explained fraction at 68', (X[y,66].max()*np.sqrt(67)+67)/511)
    write('spacing68-features.tsv', [
        dict(bp=p, weight=w[i], weight_rank=1+int((w>w[i]).sum()),
             graph_fraction=(F[best,i]*np.sqrt(p-1)+p-1)/511, standardized_score=z[best,i],
             score_contribution=z[best,i]*w[i], training_three_step_spans=spans[p],
             training_windows_with_peak=int(((X[y].argmax(1)+2)==p).sum()))
        for i,p in enumerate(LAGS)])
    del z
    records = []

    def run(name, keep=None, omit=(), only=()):
        keep = np.ones(len(y),dtype=bool) if keep is None else keep
        cols = np.isin(LAGS,only) if only else ~np.isin(LAGS,omit)
        fit = np.ascontiguousarray(X[keep][:,cols])
        ss = StandardScaler().fit(fit)
        # alpha=1/C in scikit-learn 1.10. Match C=0.001 in the locked pipeline.
        clf = LogisticRegression(alpha=1000, max_iter=350, class_weight='balanced', tol=1e-5)
        clf.fit(ss.transform(fit), y[keep])
        weights = dict(zip(LAGS[cols], clf.coef_[0]))
        pred = clf.decision_function(ss.transform(F[:,cols]))
        if name=='full':
            assert np.max(np.abs(pred-original)) < 1e-5
        row = dict(check=name, positives=y[keep].sum(), negatives=(~y[keep]).sum(),
                   weight68=weights.get(68,'NA'), best_locus_rank=rank(pred),
                   omitted_positive_labels=','.join(str(k) for k in sorted(set(counts)-set(ids[keep & y]))))
        records.append(row)
        print(name, row['weight68'], row['best_locus_rank'], flush=True)

    run('full')
    run('only68', only=(68,))
    run('only22_43_68', only=(22,43,68))
    run('exclude22_43', omit=(22,43))
    run('exclude68', omit=(68,))
    run('exclude17_34_68', omit=(17,34,68))
    run('exclude_2_peak_windows', ~peak68)
    run('exclude_2_peak_contigs', ~np.isin(meta[:,0],meta[peak68,0]))
    # Remove positive rows centered on the flagged intervals. Do not relabel them.
    run('exclude_68_spanning_intervals', ~flag)
    run('exclude_68_spanning_contigs', ~np.isin(meta[:,0],meta[flag,0]))
    rng = np.random.default_rng(68127)
    strata = Counter(counts[i] for i in flagged)
    for rep in range(20):
        # Sample without replacement within each size class, allowing overlap with flagged.
        drop = [int(v) for n,k in sorted(strata.items()) for v in
                rng.choice(sorted(i for i in counts if counts[i]==n), k, replace=False)]
        assert len(set(drop))==58 and np.isin(ids, drop).sum()==276
        run(f'matched_{rep+1:02}', ~np.isin(ids, drop))
    write('spacing68-refits.tsv',records)
    print('Matched rank distribution',Counter(r['best_locus_rank'] for r in records[-20:]))
    print('Matched weight min median max',np.percentile([r['weight68'] for r in records[-20:]],[0,50,100]))


if __name__=='__main__':
    main()
