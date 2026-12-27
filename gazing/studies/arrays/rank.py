import csv,subprocess,zipfile,sys,gzip,collections,json
from read import out,old,base,index,bases
def table(name):
    with open(out/name) as f:return list(csv.DictReader(f,delimiter="\t"))
def save(name,h,rows):
    with open(out/name,"w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(h.split());w.writerows(rows)
def targets(tag):
    paths=table(tag+"-paths.tsv")
    kept=[]
    for r in sorted(paths,key=lambda x:-int(x['units'])):
        a,b=int(r["start"]),int(r["end"])
        if not any(t[0]==r['id'] and t[1]<b and t[2]>a for t in kept):
            kept.append((r["id"],a,b,"chain"+str(len(kept)+1),r["strand"],r["units"],r["first"]))
    save(tag+"-structural.tsv","id start end label strand units first",kept)
    if tag=="E":
        with open(old/"stage01/E/labels.tsv") as f:
            true={(r['id'],int(r['start']),int(r['end']),r['strand'],r['units'],r['first']) for r in csv.DictReader(f,delimiter='\t')}
        assert {(*r[:3],*r[4:]) for r in kept}==true and len(kept)==248
        print("Exact positive control",len(kept));return
    rows=[row[:4] for row in kept]
    if tag=="hg38":
        examples={"ENST00000698834.1":(8,15),"ENST00000649256.2":(3,3),"ENST00000589765.1":(2,2)}
        exons=[]
        with gzip.open(old/"inputs/wgEncodeGencodeCompV44.txt.gz","rt") as f:
            for t in csv.reader(f,delimiter="\t"):
                if t[1] not in examples or t[2] not in ("chr6","chr19"):continue
                xs=list(zip(map(int,t[9].rstrip(",").split(",")),map(int,t[10].rstrip(",").split(","))))
                if t[3]=="-":xs.reverse()
                idx,num=examples[t[1]]
                track=json.loads((base/tag/"annotations"/(t[2]+".json")).read_bytes())
                pairs={tuple(cds[i:i+2]) for _,_,_,gene,cds in track if gene==t[12] for i in range(0,len(cds),2)}
                for j in range(idx-1,idx-1+num):
                    a,b=xs[j]; lab=t[12]+"-"+str(j+1)
                    rows.append((t[2],a,b,lab))
                    exons.append([t[12],t[1],t[2],a,b,t[3],j+1,b-a,int((a,b) in pairs)])
        assert len(exons)==20
        save("examples.tsv","gene transcript id start end strand index nt sameCDSintervalV49",exons)
    save(tag+"-targets.tsv","id start end label",rows)
    called=lambda t:sum(int(r["called"]) for r in table(t+"-inputs.tsv"))
    budget=round(100*called(tag)/called("E"))
    subprocess.run([out/"rank",out,tag,str(budget)],check=True)
    seen=set();matches=[]
    for c in table(tag+"-density.tsv"):
        x=int(c["start"])+int(c["width"])//2
        possible=sorted((max(0,a-x,x-b+1),abs(a+b-1-2*x),label) for chrom,a,b,label,*_ in kept if chrom==c["id"] and label not in seen)
        if possible and possible[0][0]<=128:
            d,_,lab=possible[0];seen.add(lab)
            matches.append((lab,c["rank"],c["id"],x,c["width"],d))
    save(tag+"-matched.tsv","label rank id center width distance",matches)
    print(tag,budget,matches)
    # Carry through enough context for exact re-scoring with the original JavaScript.
    checks=[]
    with zipfile.ZipFile("local-data/hg38-self-host.zip") as z:
        meta=index(tag)
        for name in ("sample","calls","near"):
            for r in table(tag+'-'+name+'.tsv'):
                a,w=int(r.get("windowStart",r["start"])),int(r['width']);c=meta[r['id']]
                left=max(0,a-11)
                seq=bases(tag,c,z,left,a+w)
                left+=seq.rfind(b"\4")+1;seq=seq[seq.rfind(b"\4")+1:]
                assert len(seq)>=w and 4 not in seq
                checks.append([name,r["id"],left,a,w,r["score"],seq.hex()])
    save(tag+"-check.tsv","group id origin start width score codes",checks)
if __name__=="__main__":
    for tag in sys.argv[1:]:targets(tag)
