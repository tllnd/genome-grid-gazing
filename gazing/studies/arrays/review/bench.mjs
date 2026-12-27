import {readFileSync,writeFileSync} from "node:fs";
import assert from "node:assert/strict";
import {bank,renderer} from "../../echo/kernels.mjs";
import {graph} from "../../echo/graph.mjs";
const dir="local-data/arrays/review/",render=renderer(bank({feedback:.75}));
function rows(file){
  const [h,...v]=readFileSync(file,"utf8").trim().split("\n").map(s=>s.split("\t"));
  return v.map(row=>Object.fromEntries(h.map((x,i)=>[x,row[i]])));
}
const prior=new Map(rows("local-data/arrays/hg38-near.tsv").filter(r=>r.width==="256").map(r=>[r.label,+r.score]));
const output=[];
for(const {dna,...r} of rows(dir+"window-input.tsv")){
  const x=Uint8Array.from(dna,b=>"TCAG".indexOf(b)),t=render(x,0,x.length,+r.origin);
  let mid,inside=-1,padded=-1;
  for(let a=+r.first;a<=+r.last;a+=32){
    const s=Math.fround(graph(t,a-r.origin,256,22));
    if(a===+r.mid)mid=s;
    if(a+128>=r.start&&a+128<r.end)inside=Math.max(inside,s);
    padded=Math.max(padded,s);
  }
  assert(inside>=mid && padded>=inside);
  if(r.role==="human")assert(Math.abs(padded-prior.get(r.label))<1e-7,"Prior maximum disagrees for "+r.label);
  output.push({...r,midScore:mid,inside,padded});
}
writeFileSync(dir+"scores.tsv",[Object.keys(output[0]),...output.map(o=>Object.values(o))].map(r=>r.join("\t")).join("\n")+"\n");
