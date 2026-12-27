import csv,math,collections,json
from rank import table
from read import index,out,old,hashlib
for tag in ("sacCer3","hg38"):
    inputs=table(tag+"-inputs.tsv")
    ref=index(tag)
    assert set(ref)==set(r["id"] for r in inputs)
    expected=collections.Counter()
    for r in inputs:
        c=ref[r['id']]
        start=0;called=0
        for a,b in c['gaps']+[[c['length']]*2]:
            assert start<=a<=b
            called+=a-start
            for w,stride in [(256,32),(1024,256),(4096,1024)]:
                expected[w]+=max(0,(a-w)//stride-(start+stride-1)//stride+1)
            start=b
        assert called==int(r['called'])
    found=collections.Counter()
    for r in table(tag+"-windows.tsv"):
        w=int(r["width"])
        assert int(r['row'])==found[w]
        found[w]+=int(r['n'])
    assert expected==found
    for w,n in found.items():
        raw=out/f"{tag}-{w}.bin"
        if raw.exists():assert raw.stat().st_size==4*n
    print("All expected windows",tag,found)
    calls=table(tag+"-calls.tsv")
    assert len(calls)==100
    assert calls[:min(100,len(table(tag+"-density.tsv")))]==table(tag+"-density.tsv")[:100]
    assert all(float(a["tail"])<=float(b["tail"]) for a,b in zip(calls,calls[1:]))
assert {r['id'] for r in table("human-motifs.tsv") if r['units']=="89"}=={"chr17"}
assert sum(int(r['sameCDSintervalV49']) for r in table("examples.tsv"))==18
assert not any(int(r['v44ShortIntrons']) or int(r['v44TinyExons']) for r in table("human-motifs.tsv"))
assert all(int(r["top100Near"])==0 for r in table("scan-summary.tsv"))
print("Cross-checks passed")
