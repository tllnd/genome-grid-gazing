"""Build one offline HTML file with all intervals and links to the primary sources."""
from util import *
d=Path(sys.argv[1])
def table(name):
    with (d/name).open() as f:return list(csv.DictReader(f))
data=[table('ciliate-summary.csv'),table('ciliate-evidence.csv'),read(d/'boundary/verified.tsv')]
assert [len(x) for x in data]==[18,1453,3]
html=(here/'atlas.html').read_text().replace('DATA_HERE',json.dumps(data,separators=(',',':')).replace('<',r'\u003c'))
(d/'ciliate-atlas.html').write_text(html)
