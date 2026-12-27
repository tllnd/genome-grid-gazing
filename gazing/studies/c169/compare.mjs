// Secondary question after the residual-site search. Does the original
// frequency band carry extra power at the 64 *other* matches?
import assert from "node:assert/strict";
import { readFileSync, writeFileSync } from "node:fs";
import { byPairs } from "./audit.mjs";
import { analyzer, indicators } from "./spectrum.mjs";
import { genome, root, tsv } from "./reference.mjs";
import { spectrogram } from "../audio.mjs";
function load(name) {
  const [header,...rows]=readFileSync(root+"/"+name+".tsv","utf8").trim().split("\n").map(x=>x.split("\t"));
  return rows.map(row=>Object.fromEntries(header.map((k,i)=>[k,row[i]])));
}
const shortlist=load("candidates").filter(p=>p.augustus_exons==="." && p.xeno_exons===".");
tsv("shortlist",shortlist);
const bed=(name,rows)=>writeFileSync(root+"/"+name+".bed",rows.map(r=>r.join("\t")).join("\n")+"\n");
bed("shortlist",shortlist.map(p=>[p.id,p.start0,p.end0,"audio_"+p.rank]));
const g=genome(),rows=load("matches-843"),scan=analyzer(256);
const evidence=[],draws=[];
let state=4339;
const rng=()=>((state=(Math.imul(state,1664525)+1013904223)>>>0)/2**32);
const band=p=>p[4]+p[5]+p[6];
const peaks=load("annotated-peaks");
for(const [i,r] of rows.entries()) {
  const a=+r.window_start0,context=a%4+32;
  const seq=g.get(r.id).bases.slice(a-context,a+256),x=seq.slice(context);
  const measure=()=>[band(scan(spectrogram(seq),context).power),band(scan(indicators(seq),context).power)];
  const observed=measure();
  assert.ok(Math.abs(observed[0]-r.seed_band)<1e-12);
  const controls=[];
  for(let j=1;j<=199;j++) {
    seq.set(byPairs(x,rng),context);
    const value=measure();
    draws.push({site:i+1,draw:j,audio:value[0],dna:value[1]});
    controls.push(value);
  }
  const result={site:i+1,id:r.id,window_start0:a};
  for(const [k,key] of ["audio","dna"].entries()) {
    const values=controls.map(v=>v[k]).sort((a,b)=>a-b);
    result[key]=observed[k];
    result[key+"_median"]=values[99];
    result[key+"_q95"]=values[189];
    result[key+"_ge"]=values.filter(t=>t>=observed[k]).length;
    result[key+"_overlap_rank"]=peaks.find(p=>p.method===key && p.id===r.id &&
      +p.start0<+r.extended_end0 && +p.end0>+r.extended_start0)?.rank||".";
  }
  evidence.push(result);
}
tsv("band-843",evidence);
tsv("null-843",draws);
bed("matches-843",rows.map((x,i)=>[x.id,x.extended_start0,x.extended_end0,"site_"+(i+1),0,x.strand]));
