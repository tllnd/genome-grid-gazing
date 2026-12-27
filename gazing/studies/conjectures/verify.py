from common import *
def sha(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
if __name__=='__main__':
    if '--before' in sys.argv:
        if root.exists():raise SystemExit('Use a new, nonexistent output path.')
        for r in tab(src/'inputs.tsv'):
            f=inp/r['name']
            assert sha(f)==r['sha256'],f
        print('All sequence and comparison inputs verified')
    else:
        for line in (root/'blind.sha256').read_text().splitlines():
            h,p=line.split();assert sha(root/p)==h,p
        files=['primary.tsv','retrieval.tsv','matches.tsv','S/labels.tsv','E/labels.tsv','S/skew_summary.tsv','E/TGA.tsv','H/result.tsv','P/tests.tsv','P/lags.tsv','E/controls.tsv','E/scramble.tsv','stability.tsv','local_nulls.tsv','flanks.tsv','H/scores.tsv','E/RNA.tsv','S/rank.tsv','P/rank.tsv','E/rank.tsv','mix.tsv','C169.tsv']
        if '--freeze' in sys.argv:
            put(src/'expected.tsv','file sha256',[(f,sha(root/f)) for f in files])
        else:
            diff=[r['file'] for r in tab(src/'expected.tsv') if sha(root/r['file'])!=r['sha256']]
            if diff:raise SystemExit(f'Check for numeric or version differences in {diff}')
            print('Verified all 22 benchmark results byte for byte.')
