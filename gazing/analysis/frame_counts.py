"""Export sequence-free counts from the original U/targets.tsv parser output."""
import csv
import sys


def counts(path, output):
    with open(path) as handle:
        rows = sorted(csv.DictReader(handle, delimiter="\t"), key=lambda r: -int(r["units"]))
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow("family pairs singleT doubleGA doubleTG singleA doubleEndT doubleStartA doubleAT singleG phase0 phase1 phase2".split())
    seen = set()
    for row in rows:
        family = row["family"]
        if family in seen:
            continue
        seen.add(family)
        e = row["exons"].split(",")
        if len(e[0]) == 2:
            e = e[1:]
        n = len(e)//2
        a, b = e[:2*n:2], e[1:2*n:2]
        assert n >= 2 and all(len(x) == 1 and len(y) == 2 for x, y in zip(a,b))
        s = "".join(e[:2*n])
        obs = [sum(s[j:j+3] == "TGA" for j in range(i,len(s)-2,3)) for i in range(3)]
        writer.writerow([family,n,a.count("T"),b.count("GA"),b.count("TG"),a.count("A"),
                         sum(x.endswith("T") for x in b),sum(x.startswith("A") for x in b),
                         b.count("AT"),a.count("G"),*obs])


if __name__ == "__main__":
    counts(sys.argv[1], sys.stdout)
